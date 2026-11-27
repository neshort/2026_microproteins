#!/usr/bin/env bash
set -euo pipefail

# Extract proteins classified as SP(Sec/SPI) by SignalP for Gram-positive
# and Gram-negative predictions, using the union of both prediction sets.
# Run from library_shortlisting/3_postsignalp_total_secreted/.

RESULTS_DIR="../2_signalp/results"
INPUT_FASTA="../1_presignalp/gut_unique_input.fasta"
OUTPUT_DIR="."

GRAM_POSITIVE_SUMMARY="$RESULTS_DIR/gut_input_gram_positive_summary.signalp5"
GRAM_NEGATIVE_SUMMARY="$RESULTS_DIR/gut_input_gram_negative_summary.signalp5"

GRAM_POSITIVE_SP="$OUTPUT_DIR/gut_input_gram_positive_sp.signalp5"
GRAM_NEGATIVE_SP="$OUTPUT_DIR/gut_input_gram_negative_sp.signalp5"
GRAM_POSITIVE_IDS="$OUTPUT_DIR/gram_positive_array_input.txt"
GRAM_NEGATIVE_IDS="$OUTPUT_DIR/gram_negative_array_input.txt"
GRAM_POSITIVE_FASTA="$OUTPUT_DIR/gut_input_gram_positive_sp_aa.fasta"
GRAM_NEGATIVE_FASTA="$OUTPUT_DIR/gut_input_gram_negative_sp_aa.fasta"
TOTAL_SECRETED_FASTA="$OUTPUT_DIR/gut_input_total_secreted.fasta"

for file in "$GRAM_POSITIVE_SUMMARY" "$GRAM_NEGATIVE_SUMMARY" "$INPUT_FASTA"; do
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

# Create the union of Gram-positive and Gram-negative secreted predictions.
awk '
    /^>/ {
        id = $1
        sub(/^>/, "", id)
        if (seen[id]++) {
            keep = 0
        } else {
            keep = 1
        }
    }
    keep {print}
' "$GRAM_POSITIVE_FASTA" "$GRAM_NEGATIVE_FASTA" > "$TOTAL_SECRETED_FASTA"

echo "Gram-positive secreted proteins: $(grep -c '^>' "$GRAM_POSITIVE_FASTA" || true)"
echo "Gram-negative secreted proteins: $(grep -c '^>' "$GRAM_NEGATIVE_FASTA" || true)"
echo "Total unique secreted proteins (union): $(grep -c '^>' "$TOTAL_SECRETED_FASTA" || true)"
echo "Outputs written to: $OUTPUT_DIR"
