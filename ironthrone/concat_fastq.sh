#!/bin/bash

# === This script concatenate multiple fastq files (v2.0 - 241210) === #
# Input: FASTQ files
# Output: Merged FASTQ file

# Function to display help message
show_help() {
    echo "Usage: $0 -o <OUTPUT_FASTQ> [--help] <INPUT_FILES...>"
    echo ""
    echo "Options:"
    echo "  -o, --output            Output FASTQ file"
    echo "  --help                  Show this help message and exit"
    echo ""
    echo "This script concatenates multiple FASTQ files into a single FASTQ file."
    echo "You can provide input files in one of the following ways:"
    echo "1. Multiple FASTQ files independently (e.g. f1.fastq f2.fastq)"
    echo "2. FASTQ files with a wildcard (e.g. FRP9_GENlib_*_R1_*.fastq.gz)"
    echo "3. A text file containing a list of input FASTQ file paths, each on a separate line"
}

# Parse command line arguments
OUTPUT_FILE=""
INPUT_FILES=()

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -o|--output) OUTPUT_FILE="$2"; shift 2 ;;
        --help) show_help; exit 0 ;;
        *) INPUT_FILES+=("$1"); shift ;;
    esac
done

# Check if output file is provided
if [ -z "$OUTPUT_FILE" ]; then
    echo "Error: Output file is required."
    show_help
    exit 1
fi

# Check if input files are provided
if [ ${#INPUT_FILES[@]} -eq 0 ]; then
    echo "Error: At least one input file is required."
    show_help
    exit 1
fi

# Initialize the output file
> "$OUTPUT_FILE"

# Process each input file
for input in "${INPUT_FILES[@]}"; do
    if [[ -f "$input" ]]; then
        # If input is a regular file and not a text file with a list of FASTQ files
        if [[ "$input" == *.fastq || "$input" == *.fastq.gz ]]; then
            if [[ "$input" == *.gz ]]; then
                gunzip -c "$input" >> "$OUTPUT_FILE"
            else
                cat "$input" >> "$OUTPUT_FILE"
            fi
        else
            # Check if it's a text file with a list of FASTQ files
            if file "$input" | grep -q "text"; then
                while IFS= read -r line; do
                    if [[ -f "$line" ]]; then
                        if [[ "$line" == *.gz ]]; then
                            gunzip -c "$line" >> "$OUTPUT_FILE"
                        else
                            cat "$line" >> "$OUTPUT_FILE"
                        fi
                    else
                        echo "Warning: File '$line' not found, skipping."
                    fi
                done < "$input"
            else
                echo "Warning: File '$input' is not a recognized FASTQ file or text file with a list of FASTQ files, skipping."
            fi
        fi
    elif compgen -G "$input" > /dev/null; then
        # If input is a wildcard pattern, concatenate matching files
        for file in $input; do
            if [[ "$file" == *.gz ]]; then
                gunzip -c "$file" >> "$OUTPUT_FILE"
            else
                cat "$file" >> "$OUTPUT_FILE"
            fi
        done
    else
        echo "Warning: No matching files for pattern '$input'"
    fi
done

echo "Concatenation complete. Output written to $OUTPUT_FILE"