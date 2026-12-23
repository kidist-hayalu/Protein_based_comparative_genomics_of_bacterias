#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_DIR"

THREADS="${THREADS:-4}"

mkdir -p logs
LOG_FILE="logs/pipeline_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1

START_TIME=$SECONDS

echo "Starting the Pipeline"

echo "Threads: $THREADS"
echo "Start: $(date)"

#Validate Manifest
python scripts/00_check_input.py --stage manifest

#Download proteins
echo "STAGE 1: Downloading proteomes"
bash scripts/01_download_proteomes.sh

#Validate downloaded fasta files
python scripts/00_check_input.py --stage raw

#Validate proteins
echo "STAGE 2: Validating proteomes"
python scripts/02_protein_proteomes.py

#Validate processed proteoms
python scripts/00_check_input.py --stage processed

#Calculate proteome statistics
echo "STAGE 3: Proteome statistics"
python scripts/03_proteome_statistics.py

#Orthology analysis
echo "STAGE 4: OrthoFinder"
bash scripts/04_orthology_analysis.sh

#Orthogroup analysis
echo "STAGE 5: Orthogroup analysis"
python scripts/05_orthogroup_analysis.py

#Phylogenetic analysis
echo "STAGE 6: Phylogenetic analysis"
python scripts/06_phylogeny.py

#Visualization
echo "STAGE 7: Visualization"
python scripts/07_visualization.py

#Orthogroup distribution analysis
echo "STAGE 8: Orthogroup distribution analysis"
python scripts/08_orthogroup_distribution_analysis.py

#Pipeline evaluation
echo "STAGE 9: Pipeline evaluation"
python scripts/09_evaluation.py

END_TIME=$SECONDS

echo "PIPELINE COMPLETED"
echo "Elapsed seconds: $((END_TIME - START_TIME))"
echo "End: $(date)"
echo "Log: $LOG_FILE"