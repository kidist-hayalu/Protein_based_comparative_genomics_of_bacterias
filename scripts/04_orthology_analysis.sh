#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="$PROJECT_DIR/data/processed/proteomes"
OUTPUT_PARENT="$PROJECT_DIR/results/orthology"
RUN_ID="run_$(date +%Y%m%d_%H%M%S)"
OUTPUT_DIR="$OUTPUT_PARENT/$RUN_ID"

THREADS="${THREADS:-4}"

PROTEOM_COUNT=$(find "$INPUT_DIR" -maxdepth 1 -type f -name "*.faa" | wc -l)

if [[ "$PROTEOM_COUNT" -lt 2 ]]; then
	echo "ERROR: Expected atleast 2 protein FASTA files."
	echo "Found: $PROTEOM_COUNT"
	exit 1
fi

mkdir -p "$OUTPUT_PARENT"

echo "Starting OrthoFinder"
echo "Species: $PROTEOM_COUNT"
echo "THREADS: $THREADS"

orthofinder \
	-f "$INPUT_DIR" \
	-t "$THREADS" \
	-a "$THREADS" \
	-o "$OUTPUT_DIR"

echo "OrthoFinder completed"