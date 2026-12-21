from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parents[1]

STAT_DIR = PROJECT_DIR / "results/proteome_statistics"
ORTHOLOGY_DIR = PROJECT_DIR / "results/orthology"
FIGURE_DIR = PROJECT_DIR / "results/figures"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)

# Protein Count Comparison
stats_file = STAT_DIR / "proteome_summary.csv"
stats = pd.read_csv(stats_file)
plt.figure(figsize=(12, 6))
plt.bar(
    stats["Species"],
    stats["Total_proteins"]
)
plt.xticks(rotation=45, ha="right")
plt.ylabel("Number of proteins")
plt.title("Predicted Protein Count Across Bacterial Species")

plt.tight_layout()
plt.savefig(
    FIGURE_DIR / "protein_counts.png",
    dpi=300
)

plt.close()

#Average Protein Length Comparison
plt.figure(figsize=(12,6))
plt.bar(
    stats["Species"],
    stats["Average_length"]
)

plt.xticks(rotation=45, ha="right")
plt.ylabel("Average length (amino acids)")
plt.title("Average Protein Length Across Species")

plt.tight_layout()

plt.savefig(
    FIGURE_DIR / "average_protein_length.png",
    dpi=300
)

plt.close()

#Orthogroup Heatmap
gene_count_files = list(
    ORTHOLOGY_DIR.rglob("Orthogroups.GeneCount.tsv")
)

if gene_count_files:

    df = pd.read_csv(
        gene_count_files[-1],
        sep="\t",
        index_col=0
    )

    if "Total" in df.columns:
        df = df.drop(columns=["Total"])

    plt.figure(figsize=(14, 10))

    log_counts = np.log1p(df.values)
    positive_counts = log_counts[log_counts > 0]
    color_max = np.percentile(positive_counts, 99) if positive_counts.size else 1.0

    plt.imshow(
        log_counts,
        aspect="auto",
        interpolation="nearest",
        vmin=0,
        vmax=color_max
    )

    plt.colorbar(label="log1p(protein count per orthogroup)")

    plt.xticks(
        range(len(df.columns)),
        df.columns,
        rotation=45,
        ha="right"
    )

    plt.xlabel("Species")
    plt.ylabel("Orthogroups")
    plt.title("Orthogroup Distribution Across Bacterial Species")

    plt.tight_layout()

    plt.savefig(
        FIGURE_DIR / "orthogroup_heatmap.png",
        dpi=300
    )

    plt.close()

else:
    print("Orthogroup gene-count file not found.")

print("Visualizations saved in:", FIGURE_DIR)