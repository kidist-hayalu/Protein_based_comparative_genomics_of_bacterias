#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="$PROJECT_DIR/data/processed/proteomes"
OUTPUT_DIR="$PROJECT_DIR/results/orthology"

mkdir -p "$OUTPUT_DIR"
THREADS=4

PROTEOM_COUNT=$(find "$INPUT_DIR" -maxdepth 1 -type f -name "*.faa" | wc -l)

if [[ "$PROTEOM_COUNT" -ne 10 ]]; then
	echo "ERROR: Expected 10 protein FASTA files."
	echo "Found: $PROTEOM_COUNT"
	exit 1
fi

echo "Starting OrthoFinder"
echo "Species: $PROTEOM_COUNT"
echo "THREADS: $THREADS"

orthofinder \
	-f "$INPUT_DIR" \
	-t "$THREADS" \
	-a "$THREADS" \
	-o "$OUTPUT_DIR"

echo "OrthoFinder completed"


