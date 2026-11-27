#!/usr/bin/env bash
#PBS -l walltime=00:30:00
#PBS -l select=1:ncpus=1:mem=5gb

set -euo pipefail

# Use the submission directory on PBS; when run locally, keep the current directory.
cd "${PBS_O_WORKDIR:-.}"

# Extract proteins classified as SP(Sec/SPI) by SignalP for Gram-positive
# and Gram-negative predictions, using the union of both prediction sets.
# Run from library_shortlisting/3_postsignalp_total_secreted/.

RESULTS_DIR="../2_signalp/results"
INPUT_FASTA="../1_presignalp/gut_unique_input.fasta"
DNA_INPUT_FASTA="isolated_gut_DNA_ID.fasta"
OUTPUT_DIR="."

GRAM_POSITIVE_SUMMARY="$RESULTS_DIR/gut_input_gram_positive_summary.signalp5"
GRAM_NEGATIVE_SUMMARY="$RESULTS_DIR/gut_input_gram_negative_summary.signalp5"

GRAM_POSITIVE_SP="$OUTPUT_DIR/gut_input_gram_positive_sp.signalp5"
GRAM_NEGATIVE_SP="$OUTPUT_DIR/gut_input_gram_negative_sp.signalp5"
GRAM_POSITIVE_IDS="$OUTPUT_DIR/gram_positive_array_input.txt"
GRAM_NEGATIVE_IDS="$OUTPUT_DIR/gram_negative_array_input.txt"
GRAM_POSITIVE_FASTA="$OUTPUT_DIR/gut_input_gram_positive_sp_aa.fasta"
GRAM_NEGATIVE_FASTA="$OUTPUT_DIR/gut_input_gram_negative_sp_aa.fasta"
GRAM_POSITIVE_UNIQUE_FASTA="$OUTPUT_DIR/gut_input_gram_positive_unique_sp_prot_seq.fasta"
GRAM_NEGATIVE_UNIQUE_FASTA="$OUTPUT_DIR/gut_input_gram_negative_unique_sp_prot_seq.fasta"
TOTAL_COMBINED_FASTA="$OUTPUT_DIR/gut_input_total_secreted_combined.fasta"
TOTAL_UNIQUE_FASTA="$OUTPUT_DIR/gut_input_total_secreted_unique.fasta"
TOTAL_UNIQUE_DNA_FASTA="$OUTPUT_DIR/gut_input_total_secreted_unique_dna.fasta"

for file in "$GRAM_POSITIVE_SUMMARY" "$GRAM_NEGATIVE_SUMMARY" "$INPUT_FASTA" "$DNA_INPUT_FASTA"; do
    if [[ ! -f "$file" ]]; then
        echo "Error: required file not found: $file" >&2
        exit 1
    fi
done

# Keep only SignalP predictions annotated as SP(Sec/SPI).
grep -F 'SP(Sec/SPI)' "$GRAM_POSITIVE_SUMMARY" > "$GRAM_POSITIVE_SP"
grep -F 'SP(Sec/SPI)' "$GRAM_NEGATIVE_SUMMARY" > "$GRAM_NEGATIVE_SP"

# Extract sequence identifiers from the summary files.
awk '{print $1}' "$GRAM_POSITIVE_SP" > "$GRAM_POSITIVE_IDS"
awk '{print $1}' "$GRAM_NEGATIVE_SP" > "$GRAM_NEGATIVE_IDS"

# Extract matching FASTA records from the original input.
awk -v ids_file="$GRAM_POSITIVE_IDS" '
    BEGIN {
        while ((getline id < ids_file) > 0) {
            wanted[id] = 1
        }
        close(ids_file)
    }
    /^>/ {
        id = $1
        sub(/^>/, "", id)
        keep = (id in wanted)
    }
    keep {print}
' "$INPUT_FASTA" > "$GRAM_POSITIVE_FASTA"

awk -v ids_file="$GRAM_NEGATIVE_IDS" '
    BEGIN {
        while ((getline id < ids_file) > 0) {
            wanted[id] = 1
        }
        close(ids_file)
    }
    /^>/ {
        id = $1
        sub(/^>/, "", id)
        keep = (id in wanted)
    }
    keep {print}
' "$INPUT_FASTA" > "$GRAM_NEGATIVE_FASTA"

# Remove duplicate amino-acid sequences within each prediction set while
# retaining the FASTA header associated with the first occurrence.
awk -v RS='>' -v FS='\n' '
    NR > 1 {
        header = $1
        sequence = ""
        for (i = 2; i <= NF; i++) {
            sequence = sequence $i
        }
        if (!seen[sequence]++) {
            print ">" header
            print sequence
        }
    }
' "$GRAM_POSITIVE_FASTA" > "$GRAM_POSITIVE_UNIQUE_FASTA"

awk -v RS='>' -v FS='\n' '
    NR > 1 {
        header = $1
        sequence = ""
        for (i = 2; i <= NF; i++) {
            sequence = sequence $i
        }
        if (!seen[sequence]++) {
            print ">" header
            print sequence
        }
    }
' "$GRAM_NEGATIVE_FASTA" > "$GRAM_NEGATIVE_UNIQUE_FASTA"

# Combine the within-set unique Gram-negative and Gram-positive FASTA files.
cat "$GRAM_NEGATIVE_UNIQUE_FASTA" "$GRAM_POSITIVE_UNIQUE_FASTA" > "$TOTAL_COMBINED_FASTA"

# Remove overlapping amino-acid sequences across both prediction sets.
# Keep the FASTA header associated with the first occurrence.
awk -v RS='>' -v FS='\n' '
    NR > 1 {
        header = $1
        sequence = ""
        for (i = 2; i <= NF; i++) {
            sequence = sequence $i
        }
        if (!seen[sequence]++) {
            print ">" header
            print sequence
        }
    }
' "$TOTAL_COMBINED_FASTA" > "$TOTAL_UNIQUE_FASTA"

# Extract DNA records associated with the final unique protein identifiers.
# The protein and DNA FASTA headers must share the same identifier in field 1.
awk -v ids_file="$TOTAL_UNIQUE_FASTA" '
    BEGIN {
        while ((getline record < ids_file) > 0) {
            if (record ~ /^>/) {
                id = record
                sub(/^>/, "", id)
                sub(/[[:space:]].*$/, "", id)
                wanted[id] = 1
            }
        }
        close(ids_file)
    }
    /^>/ {
        id = $1
        sub(/^>/, "", id)
        keep = (id in wanted)
    }
    keep {print}
' "$DNA_INPUT_FASTA" > "$TOTAL_UNIQUE_DNA_FASTA"

echo "Gram-positive secreted proteins: $(grep -c '^>' "$GRAM_POSITIVE_FASTA" || true)"
echo "Gram-negative secreted proteins: $(grep -c '^>' "$GRAM_NEGATIVE_FASTA" || true)"
echo "Gram-positive unique sequences: $(grep -c '^>' "$GRAM_POSITIVE_UNIQUE_FASTA" || true)"
echo "Gram-negative unique sequences: $(grep -c '^>' "$GRAM_NEGATIVE_UNIQUE_FASTA" || true)"
echo "Combined unique records before overlap removal: $(grep -c '^>' "$TOTAL_COMBINED_FASTA" || true)"
echo "Total unique proteins after overlap removal: $(grep -c '^>' "$TOTAL_UNIQUE_FASTA" || true)"
echo "Associated unique DNA sequences: $(grep -c '^>' "$TOTAL_UNIQUE_DNA_FASTA" || true)"
echo "Outputs written to: $OUTPUT_DIR"
