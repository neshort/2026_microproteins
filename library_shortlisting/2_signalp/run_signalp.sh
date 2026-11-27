#!/usr/bin/env bash
set -euo pipefail

# Run SignalP 5.0 on a FASTA file.
# Usage:
#   bash run_signalp.sh INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX
#
# This script is kept in the same directory as the PBS wrapper. It does not
# contain HPC-specific settings and can be run wherever SignalP is installed.
#
# Optional environment variables:
#   SIGNALP_BIN   SignalP executable; default: signalp
#   SIGNALP_ORG   SignalP organism mode; default: gram-
#   SIGNALP_BATCH Batch size; default: 100

INPUT_FASTA="${1:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX}"
OUTPUT_DIR="${2:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX}"
OUTPUT_PREFIX="${3:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX}"

SIGNALP_BIN="${SIGNALP_BIN:-signalp}"
SIGNALP_ORG="${SIGNALP_ORG:-gram-}"
SIGNALP_BATCH="${SIGNALP_BATCH:-100}"

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "Error: FASTA file not found: $INPUT_FASTA" >&2
    exit 1
fi

if ! command -v "$SIGNALP_BIN" >/dev/null 2>&1; then
    echo "Error: SignalP executable not found: $SIGNALP_BIN" >&2
    echo "Set SIGNALP_BIN or add SignalP 5.0 to PATH before running this script." >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

"$SIGNALP_BIN" \
    -fasta "$INPUT_FASTA" \
    -org "$SIGNALP_ORG" \
    -batch "$SIGNALP_BATCH" \
    -mature \
    -prefix "$OUTPUT_DIR/$OUTPUT_PREFIX"

echo "SignalP analysis complete. Outputs written to: $OUTPUT_DIR"
