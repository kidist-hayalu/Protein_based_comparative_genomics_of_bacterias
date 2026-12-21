from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pathlib import Path
import pandas as pd
from collections import Counter
import statistics

PROJECT_DIR = Path(__file__).resolve().parents[1]

PROTEIN_DIR = PROJECT_DIR / "data/processed/proteomes"
OUTPUT_DIR = PROJECT_DIR / "results/proteome_statistics"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

summary = []
composition_rows = []

for fasta_file in sorted(PROTEIN_DIR.glob("*.faa")):

    records = list(SeqIO.parse(fasta_file, "fasta"))

    lengths = []
    molecular_weights = []
    amino_acid_counts = Counter()

    standard_count = 0
    nonstandard_count = 0

    for record in records:

        sequence = str(record.seq).upper()

        lengths.append(len(sequence))

        # ProtParam calculations use the 20 standard amino acids.
        if sequence and set(sequence) <= STANDARD_AA:

            analysis = ProteinAnalysis(sequence)

            molecular_weights.append(
                analysis.molecular_weight()
            )

            amino_acid_counts.update(sequence)
            standard_count += 1

        else:
            nonstandard_count += 1

    total_aa = sum(amino_acid_counts.values())

    composition = {
        aa: (
            amino_acid_counts[aa] / total_aa * 100
            if total_aa else 0
        )
        for aa in sorted(STANDARD_AA)
    }

    composition_rows.append({
        "Species": fasta_file.stem,
        **composition
    })

    summary.append({
        "Species": fasta_file.stem,
        "Total_proteins": len(records),
        "Standard_only_proteins": standard_count,
        "Proteins_with_nonstandard_residues": nonstandard_count,
        "Average_length": statistics.mean(lengths) if lengths else 0,
        "Median_length": statistics.median(lengths) if lengths else 0,
        "Minimum_length": min(lengths) if lengths else 0,
        "Maximum_length": max(lengths) if lengths else 0,
        "Average_molecular_weight_Da": (
            statistics.mean(molecular_weights)
            if molecular_weights else 0
        )
    })

summary_df = pd.DataFrame(summary)
composition_df = pd.DataFrame(composition_rows)

summary_df.to_csv(
    OUTPUT_DIR / "proteome_summary.csv",
    index=False
)

composition_df.to_csv(
    OUTPUT_DIR / "amino_acid_composition.csv",
    index=False
)

print("\nPROTEOME SUMMARY")
print(summary_df.to_string(index=False))

print("\nResults saved in:", OUTPUT_DIR)