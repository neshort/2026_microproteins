#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash run_signalp.sh INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX [-mature]
#
# The organism mode is controlled with SIGNALP_ORG, for example:
#   SIGNALP_ORG=gram- bash run_signalp.sh INPUT_FASTA OUTPUT_DIR PREFIX -mature
#   SIGNALP_ORG=gram+ bash run_signalp.sh INPUT_FASTA OUTPUT_DIR PREFIX -mature

INPUT_FASTA="${1:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX [-mature]}"
OUTPUT_DIR="${2:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX [-mature]}"
OUTPUT_PREFIX="${3:?Usage: $0 INPUT_FASTA OUTPUT_DIR OUTPUT_PREFIX [-mature]}"
MATURE_FLAG="${4:-}"

SIGNALP_BIN="${SIGNALP_BIN:-signalp}"
SIGNALP_ORG="${SIGNALP_ORG:-gram-}"
SIGNALP_BATCH="${SIGNALP_BATCH:-100}"

if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "Error: FASTA file not found: $INPUT_FASTA" >&2
    exit 1
fi

if [[ "$SIGNALP_BIN" == */* ]]; then
    if [[ ! -x "$SIGNALP_BIN" ]]; then
        echo "Error: SignalP executable not found or not executable: $SIGNALP_BIN" >&2
        exit 1
    fi
elif ! command -v "$SIGNALP_BIN" >/dev/null 2>&1; then
    echo "Error: SignalP executable not found: $SIGNALP_BIN" >&2
    echo "Set SIGNALP_BIN or add SignalP 5.0 to PATH before running this script." >&2
    exit 1
fi

if [[ -n "$MATURE_FLAG" && "$MATURE_FLAG" != "-mature" ]]; then
    echo "Error: optional fourth argument must be -mature" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

SIGNALP_ARGS=(
    -fasta "$INPUT_FASTA"
    -org "$SIGNALP_ORG"
    -batch "$SIGNALP_BATCH"
    -prefix "$OUTPUT_DIR/$OUTPUT_PREFIX"
)

if [[ "$MATURE_FLAG" == "-mature" ]]; then
    SIGNALP_ARGS+=( -mature )
fi

"$SIGNALP_BIN" "${SIGNALP_ARGS[@]}"

echo "SignalP analysis complete. Outputs written to: $OUTPUT_DIR"
