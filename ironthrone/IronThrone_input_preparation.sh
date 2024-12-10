#!/bin/bash

set -e

# === This script prepares input files for the Ironethrone pipeline (v2.0 - 241210) === #
# Input: Config files, FASTQ file
# Output: CSV file containing target name, number of reads, target line, and concatenated sequence
# Requirements: seqkit

# Function to display help message
show_help() {
    echo "Usage: $0 -f <FASTQ_R2> -r <FASTQ_R1> -o <OUTPUT_DIRECTORY> [-p <PREFIX>] [-j <NUM_JOBS>] [--help] <CONFIG_FILES...>"
    echo ""
    echo "Options:"
    echo "  -f, --fastq-r2          Input FASTQ R2 file"
    echo "  -r, --fastq-r1          Input FASTQ R1 file"
    echo "  -o, --output-directory  Output directory for CSV and FASTQ files (DEFAULT: current directory)"
    echo "  -s, --suffix            Suffix of the config files (DEFAULT: .config)"
    echo "  -p, --prefix            Prefix of the config files (DEFAULT: No prefix)"
    echo "                          Config file name is expected to be in the format [PREFIX]<TARGET_NAME><SUFFIX> (e.g. FRPtest_PrimaryCells_DUSP2_Mut1_mutation.config)"
    echo "                          (e.g. FRPtest_PrimaryCells_DUSP2_Mut1_mutation.config -> FRPtest_PrimaryCells_)"
    echo "  -n, --n_subset          Number to subset the fastq in the ironthrone run (DEFAULT: 10)"
    echo "  -j, --jobs              Number of parallel jobs (DEFAULT: 4)"
    echo "  --help                  Show this help message and exit"
    echo ""
    echo "This script processes config files specified as arguments."
    echo "For each config file, it extracts sequences from the first three lines,"
    echo "concatenates them, and searches for the concatenated sequence in the provided FASTQ file."
    echo "The script calculates the number of reads and determines a target line value."
    echo "The results are written to the specified output CSV file (ironethrone_params.csv) in the format:"
    echo "TARGET_NAME,TARGET_TOTAL_N_LINES,TARGET_N_READS,TARGET_LINE,CONCATENATED_SEQUENCE"
    echo ""
    echo "Example input file format:"
    echo "GCATCCACTTCCTGATTATAATCTT  1  25"
    echo "CTTGCCAGCGTGTTTCCAAGGGAT   27 50"
    echo "G                          26 26"
    echo "T                          26 26"
}

# Default values
OUTPUT_DIR="."
NUM_JOBS=4
SUFFIX=".config"
PREFIX=""
N_SUBSET=10

# Parse command line arguments
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--fastq-r1) FASTQ_R1="$2"; shift 2 ;;
        -f|--fastq-r2) FASTQ_R2="$2"; shift 2 ;;
        -o|--output-directory) OUTPUT_DIR="$2"; shift 2 ;;
        -s|--suffix) SUFFIX="$2"; shift 2 ;;
        -p|--prefix) PREFIX="$2"; shift 2 ;;
        -n|--n_subset) N_SUBSET="$2"; shift 2 ;;
        -j|--jobs) NUM_JOBS="$2"; shift 2 ;;
        --help) show_help; exit 0 ;;
        --) shift; CONFIG_FILES+=("$@"); break ;;
        -*) echo "Unknown option: $1"; show_help; exit 1 ;;
        *) CONFIG_FILES+=("$1"); shift ;;
    esac
done

# Check if required arguments are provided
if [ -z "$FASTQ_R2" ] || [ -z "$FASTQ_R1" ] || [ ${#CONFIG_FILES[@]} -eq 0 ]; then
    echo "Error: FASTQ R2 file, FASTQ R1 file, and at least one config file are required."
    show_help
    exit 1
fi
OUTPUT_FILE="${PREFIX}ironethrone_params.csv"

mkdir -p "$OUTPUT_DIR/target_fastqs_r2"

# Function to process each file
process_file() {
    local file="$1"
    local fastq_r2="$2"
    local fastq_r1="$3"
    local output_file="$4"
    local output_dir="$5"
    local prefix="$6"
    local suffix="$7"

    echo "Processing $file..."
    # Extract the target name from the file name
    TARGET_NAME=$(basename "$file" "$suffix")
    
    # Exclude the PREFIX part if PREFIX is provided
    if [ -n "$prefix" ]; then
        TARGET_NAME=${TARGET_NAME#$prefix}
    fi

    # Read the required lines from the file
    LINE1=$(sed -n '1p' "$file" | cut -f1)
    LINE2=$(sed -n '2p' "$file" | cut -f1)
    LINE3=$(sed -n '3p' "$file" | cut -f1)

    # Concatenate the sequences
    CONCATENATED_SEQUENCE="${LINE1}${LINE3}${LINE2}"

    # Save the result from the seqkit grep command
    seqkit grep --by-seq --max-mismatch 10 -j 16 --pattern "$CONCATENATED_SEQUENCE" "$fastq_r2" > "${output_dir}/target_fastqs_r2/${TARGET_NAME}_R2_001.fastq"
    TARGET_SUBSET_N_LINES=$(wc -l < "${output_dir}/target_fastqs_r2/${TARGET_NAME}_R2_001.fastq")

    # Calculate the number of reads
    TARGET_N_READS=$((TARGET_SUBSET_N_LINES / 4))

    # Calculate TARGET_LINE as TARGET_SUBSET_N_LINES divided by 5 and ensure it is a multiple of 4
    ## ? Adding 3 ensures that when we divide by 4 and then multiply by 4, 
    ## ? we round up to the next multiple of 4 if TARGET_N_READS is not already a multiple of 4.
    TARGET_LINE=$(( ( (TARGET_SUBSET_N_LINES / $N_SUBSET + 3) / 4 ) * 4 ))

    # Process the R1 FASTQ file
    mkdir -p "$output_dir/R1_R2_pairs/${TARGET_NAME}"
    seqkit pair -1 "$fastq_r1" -2 "${output_dir}/target_fastqs_r2/${TARGET_NAME}_R2_001.fastq" \
        --out-dir "$output_dir/R1_R2_pairs/${TARGET_NAME}" \
        -j 16
    mv "${output_dir}/R1_R2_pairs/${TARGET_NAME}/$(basename "$fastq_r1")" "${output_dir}/R1_R2_pairs/${TARGET_NAME}/${TARGET_NAME}_R1_001.fastq"

    # Append the result to the output file
    echo "${TARGET_NAME},${TARGET_SUBSET_N_LINES},${TARGET_N_READS},${TARGET_LINE},${file}" >> "${output_dir}/${output_file}" #,${CONCATENATED_SEQUENCE}
}

export -f process_file

# Initialize the output file (no header)
> "${OUTPUT_DIR}/${OUTPUT_FILE}"

# Function to limit the number of concurrent jobs
limit_jobs() {
    while [ "$(jobs | wc -l)" -ge "$NUM_JOBS" ]; do
        sleep 30
    done
}

# Run the loop with limited parallel jobs
for file in "${CONFIG_FILES[@]}"; do
    limit_jobs
    process_file "$file" "$FASTQ_R2" "$FASTQ_R1" "$OUTPUT_FILE" "$OUTPUT_DIR" "$PREFIX" "$SUFFIX" &
done

wait

echo "Output written to ${OUTPUT_DIR}/${OUTPUT_FILE}"
