from pathlib import Path
import pandas as pd
import json
from datetime import datetime

PROJECT_DIR = Path(__file__).resolve().parents[1]

RAW_DIR = PROJECT_DIR / "data/raw/proteins"
PROCESSED_DIR = PROJECT_DIR / "data/processed/proteomes"
RESULTS_DIR = PROJECT_DIR / "results"
REPORT_DIR = RESULTS_DIR / "evaluation"

REPORT_DIR.mkdir(parents=True, exist_ok=True)

raw_files = list(RAW_DIR.glob("*.faa"))
processed_files = list(PROCESSED_DIR.glob("*.faa"))

checks = {
    "Raw_protein_files": len(raw_files),
    "Processed_protein_files": len(processed_files),
    "Validation_report_exists": (
        RESULTS_DIR / "validation/validation_report.csv"
    ).exists(),
    "Proteome_summary_exists": (
        RESULTS_DIR / "proteome_statistics/proteome_summary.csv"
    ).exists(),
    "Orthogroup_analysis_exists": (
        RESULTS_DIR / "orthology/summary/orthogroup_summary.csv"
    ).exists(),
    "Phylogenetic_tree_exists": (
        RESULTS_DIR / "phylogeny/species_tree.nwk"
    ).exists(),
    "Phylogenetic_figure_exists": (
        RESULTS_DIR / "figures/species_phylogenetic_tree.png"
    ).exists()
}

checks["All_ten_raw_files_present"] = len(raw_files) == 10
checks["All_ten_processed_files_present"] = len(processed_files) == 10

checks["Pipeline_outputs_complete"] = all([
    checks["All_ten_processed_files_present"],
    checks["Validation_report_exists"],
    checks["Proteome_summary_exists"],
    checks["Orthogroup_analysis_exists"],
    checks["Phylogenetic_tree_exists"],
    checks["Phylogenetic_figure_exists"]
])

report = {
    "evaluation_date": datetime.now().isoformat(),
    "checks": checks
}

with open(REPORT_DIR / "evaluation_report.json", "w") as file:
    json.dump(report, file, indent=4)

print(json.dumps(report, indent=4))