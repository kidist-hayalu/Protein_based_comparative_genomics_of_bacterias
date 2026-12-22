#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

MANIFEST="$PROJECT_DIR/data/metadata/dataset_manifest.csv"
DOWNLOAD_DIR="$PROJECT_DIR/data/raw/downloads"
RAW_DIR="$PROJECT_DIR/data/raw/proteins"

mkdir -p "$DOWNLOAD_DIR" "$RAW_DIR"

THREADS="${THREADS:-4}"

CONDA_ENV="${CONDA_ENV:-comparative_genomics}"
if command -v datasets >/dev/null 2>&1; then
    DATASETS_CMD=(datasets)
elif command -v conda >/dev/null 2>&1; then
    conda run -n "$CONDA_ENV" datasets --version >/dev/null || {
        echo "ERROR: NCBI Datasets CLI is unavailable in Conda environment '$CONDA_ENV'." >&2
        exit 1
    }
    DATASETS_CMD=(conda run -n "$CONDA_ENV" datasets)
else
    echo "ERROR: 'datasets' is not on PATH and Conda is unavailable. Activate '$CONDA_ENV' or add Conda to PATH." >&2
    exit 1
fi

echo "Starting protein retrieval..."

while IFS=, read -r species strain phylum accession ||  [[ -n "$species" ]]
do

    accession=${accession%$'\r'}
    [[ "$species" == "species" ]] && continue
    [[ -z "$species" ]] && continue
    slug=$(printf '%s' "$species" |
        tr '[:upper:]' '[:lower:]' |
        sed -E 's/[^a-z0-9]+/_/g; s/^_//; s/_$//')

    if [[ -z "$species" || -z "$accession" || "$accession" == "TO_BE_VERIFIED" ]]; then
        echo "ERROR: Accession not verified for $species ($strain)"
        exit 1
    fi

    echo "Downloading: $species - $strain"

    ZIP_FILE="$DOWNLOAD_DIR/${slug}.zip"
    EXTRACT_DIR="$DOWNLOAD_DIR/${slug}"

    mkdir -p "$EXTRACT_DIR"

    "${DATASETS_CMD[@]}" download genome accession "$accession" \
        --include protein \
        --filename "$ZIP_FILE"

    unzip -q -o "$ZIP_FILE" -d "$EXTRACT_DIR"

    PROTEIN_FILE=$(find "$EXTRACT_DIR" \
        -type f -name "protein.faa" -print -quit)

    if [[ -z "$PROTEIN_FILE" ]]; then
        echo "ERROR: No protein.faa found for $slug"
        exit 1
    fi

    cp "$PROTEIN_FILE" "$RAW_DIR/${slug}.faa"

    echo "Saved: $RAW_DIR/${slug}.faa"

done < "$MANIFEST"

echo "Protein retrieval completed."