#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

cd "$PROJECT_DIR"

THREADS=4

mkdir -p logs

LOG_FILE="logs/pipeline_$(date +%Y%m%d_%H%M%S).log"

exec > >(tee -a "$LOG_FILE") 2>&1

START_TIME=$SECONDS

echo "=================================="
echo "COMPARATIVE PROTEOMICS PIPELINE"
echo "=================================="

echo "Threads: $THREADS"
echo "Start: $(date)"

# Stage 1: Download proteins
echo "STAGE 1: Downloading proteomes"

bash scripts/01_download_proteomes.sh

# Stage 2: Validate proteins
echo "STAGE 2: Validating proteomes"

python scripts/02_validate_proteomes.py

# Stage 3: Calculate proteome statistics
echo "STAGE 3: Proteome statistics"

python scripts/03_proteome_statistics.py

# Stage 4: Orthology analysis
echo "STAGE 4: OrthoFinder"

bash scripts/04_orthology_analysis.sh

# Stage 5: Orthogroup analysis
echo "STAGE 5: Orthogroup analysis"

python scripts/05_orthogroup_analysis.py

# Stage 6: Phylogenetic analysis
echo "STAGE 6: Phylogenetic analysis"

python scripts/06_phylogeny.py

# Stage 7: Visualization
echo "STAGE 7: Visualization"

python scripts/07_visualization.py

END_TIME=$SECONDS

echo "=================================="
echo "PIPELINE COMPLETED"
echo "Elapsed seconds: $((END_TIME - START_TIME))"
echo "End: $(date)"
echo "Log: $LOG_FILE"
echo "=================================="