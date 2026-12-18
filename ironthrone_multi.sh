#!/bin/bash

set -euo pipefail
# === IronThrone Multi Pipeline Runner (v4.2) === #
#
# This script runs the IronThrone-Multi pipeline using a parameter file describing all required inputs.
#
# PARAMS_FILE format:
#   [R1-fastqs]                List of R1 fastq files (one per line)
#   [R2-fastqs]                List of R2 fastq files (one per line)
#   [config-files]             List of config files (one per line)
#   [barcode-whitelist]        Path to barcode whitelist file
#   [expected-sequence-csv]    Path to expected sequence CSV file (optional)
#   [ironthrone-args]          Comma-separated key-value pairs for pipeline arguments
#
# Output:
#   - Results for each target in <ID>_Results/<TARGET>/
#   - Final merged output for each target: <TARGET>.summTable.concat.umi_collapsed.txt
#   - Post-processed output for each target: <TARGET>.ironthrone_out_pp.csv
#   - Combined post-processed output: <ID>_Results/ironthrone_out_pp.csv
#   - Processed input files in <ID>_Results/processed_input/
#
# Requirements:
#   - bash, seqkit, GNU parallel, Python, pandas, numpy
#
# Example usage:
#   ./ironthrone_multi.sh --id myRun --params ./input/params.txt

strip_trailing_cr() {
    printf '%s' "${1%$'\r'}"
}

trim_field() {
    local value
    value="$(strip_trailing_cr "$1")"
    value="${value#"${value%%[![:space:]]*}"}"
    value="${value%"${value##*[![:space:]]}"}"
    printf '%s' "$value"
}

resolve_config_path() {
    local config_file="$1"
    local config_basename resolved

    if [ -f "$config_file" ]; then
        printf '%s' "$config_file"
        return 0
    fi

    config_basename="$(basename "$config_file")"
    resolved="${CONFIG_FILES_BY_BASENAME[$config_basename]:-}"
    if [ -n "$resolved" ] && [ -f "$resolved" ]; then
        printf '%s' "$resolved"
        return 0
    fi

    printf '%s' "$config_file"
    return 1
}

expand_config_entries() {
    local entry config_dir=""
    local dir_count=0
    local -a explicit_files=()
    local -a expanded_files=()

    if [ ${#CONFIG_FILE_ENTRIES[@]} -eq 0 ]; then
        echo "Error: [config-files] section is empty." >&2
        exit 1
    fi

    for entry in "${CONFIG_FILE_ENTRIES[@]}"; do
        if [ -d "$entry" ]; then
            dir_count=$((dir_count + 1))
            config_dir="$entry"
        else
            explicit_files+=("$entry")
        fi
    done

    if [ "$dir_count" -gt 1 ]; then
        echo "Error: [config-files] accepts at most one directory." >&2
        exit 1
    fi

    if [ "$dir_count" -eq 1 ] && [ ${#explicit_files[@]} -gt 0 ]; then
        echo "Error: [config-files] cannot mix a directory with individual config files." >&2
        exit 1
    fi

    if [ "$dir_count" -eq 1 ]; then
        while IFS= read -r -d '' entry; do
            expanded_files+=("$entry")
        done < <(find "$config_dir" -maxdepth 1 -type f -name '*.config' -print0 | sort -z)

        if [ ${#expanded_files[@]} -eq 0 ]; then
            echo "Error: no .config files found in directory: $config_dir" >&2
            exit 1
        fi

        CONFIG_FILES=("${expanded_files[@]}")
        return 0
    fi

    CONFIG_FILES=("${explicit_files[@]}")
}

# Print the first header line of a FASTQ file (plain or gzipped).
fastq_first_header() {
    local fastq="$1"

    if [[ "$fastq" == *.gz ]]; then
        # head closes the pipe after one line, so zcat exits with SIGPIPE; that is expected.
        zcat -- "$fastq" 2>/dev/null | head -n 1 || true
    else
        head -n 1 -- "$fastq"
    fi
}

# Print the read number (1 or 2) recorded in a FASTQ header, or nothing if the header has none.
#   Illumina CASAVA >= 1.8:  @<instrument>:...:<y> 2:N:0:<index>
#   Older style:             @<read id>/2
fastq_read_number() {
    local header
    header="$(strip_trailing_cr "$1")"

    if [[ "$header" =~ [[:space:]]([12]):[YN]:[0-9]+ ]]; then
        printf '%s' "${BASH_REMATCH[1]}"
    elif [[ "$header" =~ /([12])$ ]]; then
        printf '%s' "${BASH_REMATCH[1]}"
    fi
}

# Catch a mixed-up [R1-fastqs] / [R2-fastqs] section before the long subsetting step.
# A barcode/UMI FASTQ supplied as R2 does not fail on its own: seqkit simply matches no reads.
validate_fastq_inputs() {
    local errors=0
    local i fastq expected resolved read_number
    local -a files=()
    local -a expected_read_numbers=()
    local -A seen_in_section=()

    if [ ${#R1_FASTQ_FILES[@]} -eq 0 ] || [ ${#R2_FASTQ_FILES[@]} -eq 0 ]; then
        echo "Error: [R1-fastqs] and [R2-fastqs] must each list at least one FASTQ file." >&2
        exit 1
    fi

    if [ ${#R1_FASTQ_FILES[@]} -ne ${#R2_FASTQ_FILES[@]} ]; then
        echo "Error: [R1-fastqs] lists ${#R1_FASTQ_FILES[@]} file(s) but [R2-fastqs] lists ${#R2_FASTQ_FILES[@]}." >&2
        exit 1
    fi

    for fastq in "${R1_FASTQ_FILES[@]}"; do
        files+=("$fastq")
        expected_read_numbers+=(1)
    done
    for fastq in "${R2_FASTQ_FILES[@]}"; do
        files+=("$fastq")
        expected_read_numbers+=(2)
    done

    for i in "${!files[@]}"; do
        fastq="${files[$i]}"
        expected="${expected_read_numbers[$i]}"

        if [ ! -f "$fastq" ]; then
            echo "Error: [R${expected}-fastqs] file does not exist: $fastq" >&2
            errors=$((errors + 1))
            continue
        fi

        resolved="$(readlink -f -- "$fastq")"
        if [ -n "${seen_in_section[$resolved]:-}" ]; then
            echo "Error: the same FASTQ file is listed in ${seen_in_section[$resolved]} and [R${expected}-fastqs]: $fastq" >&2
            errors=$((errors + 1))
        fi
        seen_in_section[$resolved]="[R${expected}-fastqs]"

        read_number="$(fastq_read_number "$(fastq_first_header "$fastq")")"
        if [ -n "$read_number" ] && [ "$read_number" != "$expected" ]; then
            echo "Error: [R${expected}-fastqs] file holds read ${read_number} records according to its FASTQ header: $fastq" >&2
            errors=$((errors + 1))
        fi
    done

    if [ "$errors" -gt 0 ]; then
        echo "Check the [R1-fastqs] and [R2-fastqs] sections of $PARAMS_FILE." >&2
        echo "R1 is the cell barcode + UMI read; R2 is the read that contains the target sequence." >&2
        exit 1
    fi
}

# Function to display help message
show_help() {
    echo "Usage: $0 --id <ID> --params <PARAMS_FILE> [-o|--outdir <OUTPUT_DIR>] [--iron_throne_dir <IRONTHRONE_DIR>] [--skip-input-prep]"
    echo ""
    echo "Options (Required):"
    echo "  --id                    ID for the run"
    echo "  --params                Path to the parameters file"
    echo ""
    echo "Options (Optional):"
    echo "  -o, --outdir            Output directory (default: <ID>_Results)"
    echo "  --iron_throne_dir       Directory containing IronThrone scripts (default: the directory of this script)"
    echo "  --skip-input-prep       Skip the input preparation step"
    echo "  --help                  Show this help message and exit"
    echo ""
    echo "This script runs the IronThrone pipeline using the specified parameters file."
    echo "It also writes a combined post-processed CSV: <OUTPUT_DIR>/ironthrone_out_pp.csv."
    echo "The parameters file should contain sections with headers and values as described below:"
    echo ""
    echo "[R1-fastqs]"
    echo "Path to R1_001.fastq FASTQ files, one per line (one per lane)"
    echo ""
    echo "[R2-fastqs]"
    echo "Path to R2_001.fastq FASTQ files, one per line (one per lane)"
    echo ""
    echo "[config-files]"
    echo "Path to configuration files, one per line (one per target)"
    echo "Or a single directory containing .config files"
    echo "Filename convention: <PREFIX>_<target_name>_[mutation|barcode].config"
    echo "e.g. FRP9_GENlib_IRF8_Mut1_mutation.config"
    echo ""
    echo "[barcode-whitelist]"
    echo "Path to the barcode whitelist file (specific to protocol)"
    echo ""
    echo "[expected-sequence-csv]"
    echo "Path to the expected sequence CSV file (optional)"
    echo ""
    echo "[ironthrone-args]"
    echo "IronThrone arguments, one <key>,<value> pair per line"
    echo "e.g. prefix,FRP9_GENlib_"
    echo "     suffix,_mutation.config"
    echo "     max-mismatch,0.2"
}

# Set default values
ID=""
PARAMS_FILE=""
IRONTHRONE_DIR="$(dirname $(readlink -f $0))"
SKIP_INPUT_PREP=false
PYTHON_BIN="${PYTHON_BIN:-$(command -v python || true)}"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        --id) ID="$2"; shift ;;
        --params) PARAMS_FILE="$2"; shift ;;
        -o|--outdir) OUTDIR="$2"; shift ;;
        --iron_throne_dir) IRONTHRONE_DIR="$2"; shift ;;
        --skip-input-prep) SKIP_INPUT_PREP=true ;;
        --help) show_help; exit 0 ;;
        *) echo "Unknown option: $1"; show_help; exit 1 ;;
    esac
    shift
done

# Check if required arguments are provided
if [ -z "$ID" ] || [ -z "$PARAMS_FILE" ]; then
    echo "Error: --id and --params are required."
    show_help
    exit 1
fi

if [ ! -f "$PARAMS_FILE" ]; then
    echo "Error: params file not found: $PARAMS_FILE" >&2
    exit 1
fi

# If OUTDIR is not set, use the $ID_result in current directory
OUTDIR=${OUTDIR:-"${ID}_Results"}
mkdir -p $OUTDIR

if [ -z "$PYTHON_BIN" ] || [ ! -x "$PYTHON_BIN" ]; then
    echo "Error: active python interpreter not found in PATH" >&2
    exit 1
fi

declare -A ironthrone_args
declare -A CONFIG_FILES_BY_BASENAME
declare -a R1_FASTQ_FILES
declare -a R2_FASTQ_FILES
declare -a CONFIG_FILE_ENTRIES
declare -a CONFIG_FILES
EXPECTED_SEQUENCE_CSV=""
BARCODE_WHITELIST=""
section=""

while IFS= read -r line || [ -n "$line" ]; do
    line="$(trim_field "$line")"
    if [[ $line =~ ^\[.*\]$ ]]; then
        section=${line:1:-1}
    elif [[ -n $line ]]; then
        if [[ $section == "ironthrone-args" ]]; then
            IFS=',' read -r key value <<< "$line"
            key="$(trim_field "$key")"
            value="$(trim_field "$value")"
            ironthrone_args[$key]=$value
        elif [[ $section == "R1-fastqs" ]]; then
            R1_FASTQ_FILES+=("$line")
        elif [[ $section == "R2-fastqs" ]]; then
            R2_FASTQ_FILES+=("$line")
        elif [[ $section == "config-files" ]]; then
            CONFIG_FILE_ENTRIES+=("$line")
        elif [[ $section == "barcode-whitelist" ]]; then
            BARCODE_WHITELIST="$line"
        elif [[ $section == "expected-sequence-csv" ]]; then
            EXPECTED_SEQUENCE_CSV="$line"
        else
            echo "$section: $line"
        fi
    fi
done < "$PARAMS_FILE"

expand_config_entries

# The whitelist is first read by IronThrone itself, i.e. only after the long input preparation step.
if [ -z "$BARCODE_WHITELIST" ]; then
    echo "Error: [barcode-whitelist] section is missing or empty in $PARAMS_FILE" >&2
    exit 1
fi

if [ ! -f "$BARCODE_WHITELIST" ]; then
    echo "Error: barcode whitelist file does not exist: $BARCODE_WHITELIST" >&2
    exit 1
fi

for config_file in "${CONFIG_FILES[@]}"; do
    CONFIG_FILES_BY_BASENAME["$(basename "$config_file")"]="$config_file"
done

# Preprocess Arguments
PREFIX=${ironthrone_args[prefix]:-""}
SUFFIX=${ironthrone_args[suffix]:-".config"}
MAX_MISMATCH=${ironthrone_args[max-mismatch]:-0.2}

# IronThrone arguments with default values
UMILEN=${ironthrone_args[umilen]:-12}
BCLEN=${ironthrone_args[bclen]:-16}
MMTCH=${ironthrone_args[mmtch]:-0.2}
DUPCUT=${ironthrone_args[dupcut]:-2}
PCT_READ_THRESHOLD=${ironthrone_args[pcr_read_threshold]:-${ironthrone_args[pct_read_threshold]:-0.75}}
JOBS=${ironthrone_args[jobs]:-4}
THREADS_IRONTHRONE=${ironthrone_args[threads_ironthrone]:-8}

if [ "$SKIP_INPUT_PREP" = false ]; then
    validate_fastq_inputs

    # 1. Concatenates multiple FASTQ files into a single FASTQ file or copies the single FASTQ file
    mkdir -p $OUTDIR/processed_input
    
    # Check if first R1 file is gzipped to determine extension
    if [[ "${R1_FASTQ_FILES[0]}" == *.gz ]]; then
        R1_EXT=".fastq.gz"
    else
        R1_EXT=".fastq"
    fi
    if [ ${#R1_FASTQ_FILES[@]} -gt 1 ]; then
        echo "Concatenating R1 FASTQ files..."
        cat "${R1_FASTQ_FILES[@]}" > $OUTDIR/processed_input/${ID}_R1${R1_EXT}
    elif [ ${#R1_FASTQ_FILES[@]} -eq 1 ]; then
        echo "Copying single R1 FASTQ file..."
        cp "${R1_FASTQ_FILES[0]}" $OUTDIR/processed_input/${ID}_R1${R1_EXT}
    fi

    # Check if first R2 file is gzipped to determine extension
    if [[ "${R2_FASTQ_FILES[0]}" == *.gz ]]; then
        R2_EXT=".fastq.gz"
    else
        R2_EXT=".fastq"
    fi
    if [ ${#R2_FASTQ_FILES[@]} -gt 1 ]; then
        echo "Concatenating R2 FASTQ files..."
        cat "${R2_FASTQ_FILES[@]}" > $OUTDIR/processed_input/${ID}_R2${R2_EXT}
    elif [ ${#R2_FASTQ_FILES[@]} -eq 1 ]; then
        echo "Copying single R2 FASTQ file..."
        cp "${R2_FASTQ_FILES[0]}" $OUTDIR/processed_input/${ID}_R2${R2_EXT}
    fi

    echo "Processing config files to get parameter values for IronThrone..."
    bash ${IRONTHRONE_DIR}/IronThrone_input_preparation.sh \
        --fastq-r1 $OUTDIR/processed_input/${ID}_R1${R1_EXT} \
        --fastq-r2 $OUTDIR/processed_input/${ID}_R2${R2_EXT} \
        --prefix "$PREFIX" \
        --suffix "$SUFFIX" \
        -o $OUTDIR/processed_input \
        --n_subset ${ironthrone_args[n_subset]:-10} \
        -j $JOBS \
        --ironthrone-dir $IRONTHRONE_DIR \
        --expected-sequence-csv "$EXPECTED_SEQUENCE_CSV" \
        --max-mismatch "$MAX_MISMATCH" \
        "${CONFIG_FILES[@]}"
else
    echo "Skipping input preparation step..."
fi

PARAMS_CSV="$OUTDIR/processed_input/${PREFIX}ironethrone_params.csv"
if [ ! -f "$PARAMS_CSV" ]; then
    echo "Error: processed params CSV not found: $PARAMS_CSV" >&2
    echo "If you are using --skip-input-prep, point --outdir to an existing results directory with processed_input/" >&2
    exit 1
fi

# 3. Run IronThrone for each target
while IFS=',' read -r TARGET_NAME TARGET_TOTAL_N_LINES TARGET_N_READS TARGET_LINE CONFIG_FILE || [[ -n "${TARGET_NAME}${TARGET_TOTAL_N_LINES}${TARGET_N_READS}${TARGET_LINE}${CONFIG_FILE}" ]]; do
    TARGET_NAME="$(trim_field "${TARGET_NAME:-}")"
    TARGET_TOTAL_N_LINES="$(trim_field "${TARGET_TOTAL_N_LINES:-}")"
    TARGET_N_READS="$(trim_field "${TARGET_N_READS:-}")"
    TARGET_LINE="$(trim_field "${TARGET_LINE:-}")"
    CONFIG_FILE="$(trim_field "${CONFIG_FILE:-}")"
    RESOLVED_CONFIG_FILE="$(resolve_config_path "$CONFIG_FILE" || true)"

    if [ "$RESOLVED_CONFIG_FILE" != "$CONFIG_FILE" ]; then
        echo "Resolved cached config path for ${TARGET_NAME}: $CONFIG_FILE -> $RESOLVED_CONFIG_FILE"
        CONFIG_FILE="$RESOLVED_CONFIG_FILE"
    fi

    R1_FASTQ_FILE="$OUTDIR/processed_input/R1_R2_pairs/${TARGET_NAME}/${TARGET_NAME}_R1_001.fastq"
    R2_FASTQ_FILE="$OUTDIR/processed_input/R1_R2_pairs/${TARGET_NAME}/${TARGET_NAME}_R2_001.fastq"

    # Make sure all required variables are set
    if [[ -z "$TARGET_NAME" || -z "$TARGET_TOTAL_N_LINES" || -z "$TARGET_LINE" || -z "$CONFIG_FILE" ]]; then
        echo "Error: One or more required variables are empty."
        exit 1
    fi

    # Verify CONFIG_FILE has the SUFFIX
    if [[ "$CONFIG_FILE" != *"$SUFFIX" ]]; then
        echo "Error: CONFIG_FILE does not have the required suffix: $SUFFIX"
        exit 1
    fi

    if [ ! -f "$CONFIG_FILE" ]; then
        echo "Error: resolved CONFIG_FILE does not exist: $CONFIG_FILE" >&2
        exit 1
    fi

    # A target without reads has nothing to genotype, and IronThroneRunner.sh cannot split an empty FASTQ.
    if [ "$TARGET_TOTAL_N_LINES" = "0" ]; then
        echo "" >&2
        echo "WARNING: skipping IronThrone for ${TARGET_NAME}: no R2 reads matched its expected sequence." >&2
        continue
    fi

    echo ""
    # Remove "_" prefix if it exists
    SUFFIX_NO_PREFIX="${SUFFIX#_}"
    # Remove ".config" suffix if it exists
    SUFFIX_CLEAN="${SUFFIX_NO_PREFIX%.config}"
    echo "Running IronThrone for ${TARGET_NAME} ${SUFFIX_CLEAN}..."
    bash ${IRONTHRONE_DIR}/IronThroneRunner.sh \
        -f1 ${R1_FASTQ_FILE} -f2 ${R2_FASTQ_FILE} \
        -w ${BARCODE_WHITELIST} \
        -c "$CONFIG_FILE" \
        --target_lines "$TARGET_LINE" --total_lines "$TARGET_TOTAL_N_LINES" \
        --sample ${TARGET_NAME} --log ${TARGET_NAME}.log \
        --outdir ${OUTDIR}/${TARGET_NAME} --threads_ironthrone $THREADS_IRONTHRONE --jobs $JOBS \
        --umilen ${UMILEN} --bclen ${BCLEN} --mmtch ${MMTCH} \
        --dupcut ${DUPCUT} --pct_read_threshold ${PCT_READ_THRESHOLD} \
        --ironthrone_dir $IRONTHRONE_DIR --shuffle-fastq
    echo "IroneThrone run finished for $CONFIG_FILE"

    # Remove unnecessary output files
    rm -r ${OUTDIR}/${TARGET_NAME}/ironthrone_output
    rm -r ${OUTDIR}/${TARGET_NAME}/logs
    rm -r ${OUTDIR}/${TARGET_NAME}/preprocessing_fastqs
    rm -r ${OUTDIR}/${TARGET_NAME}/split_fastq

    echo ""

done < "$PARAMS_CSV"

echo "Running integrated IronThrone post-processing..."
"$PYTHON_BIN" "$IRONTHRONE_DIR/process_ironthrone_single_run.py" \
    --resultdir "$OUTDIR"

if [ -d ${OUTDIR}/processed_input/target_fastqs_r2 ]; then
    rm -r ${OUTDIR}/processed_input/target_fastqs_r2
fi

echo "Combined post-processed output: $OUTDIR/ironthrone_out_pp.csv"
