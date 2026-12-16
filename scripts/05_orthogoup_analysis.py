from pathlib import Path
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parents[1]

ORTHOLOGY_DIR = PROJECT_DIR / "results/orthology"
OUTPUT_DIR = PROJECT_DIR / "results/orthology/summary"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

gene_count_files = list(
    ORTHOLOGY_DIR.rglob("Orthogroups.GeneCount.tsv")
)

if not gene_count_files:
    raise FileNotFoundError(
        "Orthogroups.GeneCount.tsv was not found."
    )

gene_count_file = gene_count_files[-1]

df = pd.read_csv(gene_count_file, sep="\t")

# Remove the OrthoFinder Total column.
species_columns = [
    col for col in df.columns
    if col not in ["Orthogroup", "Total"]
]

if len(species_columns) != 10:
    raise ValueError(
        f"Expected 10 species columns; found {len(species_columns)}"
    )

# Orthogroups present in every species.
shared = df[
    (df[species_columns] > 0).all(axis=1)
]

# Orthogroups present in only one species.
species_specific = df[
    (df[species_columns] > 0).sum(axis=1) == 1
]

# Save results.
shared.to_csv(
    OUTPUT_DIR / "shared_orthogroups.csv",
    index=False
)

species_specific.to_csv(
    OUTPUT_DIR / "species_specific_orthogroups.csv",
    index=False
)

# Count orthogroups per species.
summary = []

for species in species_columns:

    present = (df[species] > 0).sum()
    unique = (
        (df[species] > 0) &
        ((df[species_columns] > 0).sum(axis=1) == 1)
    ).sum()

    summary.append({
        "Species": species,
        "Orthogroups_present": int(present),
        "Species_specific_orthogroups": int(unique)
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT_DIR / "orthogroup_summary.csv",
    index=False
)

print("Orthogroups shared by all species:", len(shared))
print("Species-specific orthogroups:", len(species_specific))
print(summary_df.to_string(index=False))