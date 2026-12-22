from pathlib import Path
import argparse, os, sys, numpy as np, pandas as pd, seaborn as sns, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
ENV_RESULTS_DIR = os.environ.get("RESULTS_DIR")

if ENV_RESULTS_DIR:
    DEFAULT_RESULTS_DIR = Path(ENV_RESULTS_DIR)
else:
    DEFAULT_RESULTS_DIR = PROJECT_DIR / "results"

DEFAULT_SEARCH_DIR = DEFAULT_RESULTS_DIR / "orthology"
DEFAULT_OUTPUT_DIR = DEFAULT_RESULTS_DIR / "orthogroup_analysis"

DPI = 300
TOP_VARIABLE_ORTHOGROUPS = 40
sns.set_theme(
    style="whitegrid",
    context="paper",
    font_scale=1.15
)

plt.rcParams.update({
    "figure.dpi": DPI,
    "savefig.dpi": DPI,
    "font.family": "DejaVu Sans",
    "axes.titlesize": 14,
    "axes.labelsize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

def find_gene_count_file(search_dir, input_file=None):
    if input_file:
        file_path = Path(input_file)
        if not file_path.is_file():
            raise FileNotFoundError(
                f"Input file does not exist: {file_path}"
            )
        return file_path
    
    if not search_dir.exists():
        raise FileNotFoundError(
            f"OrthoFinder directory does not exist: {search_dir}"
        )
    
    candidates = list(
        search_dir.rglob("Orthogroups.GeneCount.tsv")
    )

    if not candidates:
        raise FileNotFoundError(
            "Could not find Orthogroups.GeneCount.tsv.\n"
            f"Searched in: {search_dir}"
        )

    candidates.sort(
        key=lambda path: path.stat().st_mtime,
        reverse=True
    )

    if len(candidates) > 1:
        print("Multiple gene-count files found.")
        print(f"Using the most recently modified file:\n{candidates[0]}")

    return candidates[0]

def load_gene_count_data(file_path):

    print("\nLoading OrthoFinder gene-count data...")

    df = pd.read_csv(file_path, sep="\t")

    if df.empty:
        raise ValueError("The gene-count file is empty.")

    if "Orthogroup" not in df.columns:
        raise ValueError(
            "Expected an 'Orthogroup' column in the input file."
        )

    if df["Orthogroup"].duplicated().any():
        raise ValueError(
            "Duplicate orthogroup identifiers were found."
        )

    # Exclude identifier and total columns
    species_columns = [
        column for column in df.columns
        if column not in ["Orthogroup", "Total"]
    ]

    if len(species_columns) < 2:
        raise ValueError(
            "At least two species columns are required."
        )

    # Convert species counts to numeric values
    counts = df[species_columns].apply(
        pd.to_numeric,
        errors="coerce"
    )

    if counts.isna().any().any():
        raise ValueError(
            "Missing or non-numeric values were found "
            "in the species count columns."
        )

    if (counts < 0).any().any():
        raise ValueError(
            "Negative protein counts were found."
        )

    if not np.allclose(
        counts.to_numpy(),
        np.round(counts.to_numpy())
    ):
        raise ValueError(
            "Protein counts must be whole numbers."
        )

    counts = counts.astype(int)

    # Check the OrthoFinder Total column if available
    if "Total" in df.columns:

        totals = pd.to_numeric(
            df["Total"],
            errors="coerce"
        )

        calculated_totals = counts.sum(axis=1)

        if totals.isna().any():
            raise ValueError(
                "The Total column contains invalid values."
            )

        if not np.array_equal(
            totals.to_numpy(),
            calculated_totals.to_numpy()
        ):
            print(
                "WARNING: The Total column does not match "
                "the calculated row sums."
            )

    counts.index = df["Orthogroup"].astype(str)

    print(f"Orthogroups: {len(counts)}")
    print(f"Species: {len(species_columns)}")
    print("Species names:", ", ".join(species_columns))

    return counts

def classify_orthogroups(counts):

    print("\nClassifying orthogroups...")

    number_of_species = counts.shape[1]

    # Presence/absence matrix
    presence = counts.gt(0).astype(int)

    # Number of species containing each orthogroup
    Species_prevalence = presence.sum(axis=1)

    core_mask = Species_prevalence == number_of_species

    accessory_mask = (
        (Species_prevalence >= 2)
        & (Species_prevalence < number_of_species)
    )

    species_specific_mask = Species_prevalence == 1

    # Assign a category to every orthogroup
    categories = pd.Series(
        index=counts.index,
        dtype="object"
    )

    categories.loc[core_mask] = "Core"
    categories.loc[accessory_mask] = "Accessory"
    categories.loc[species_specific_mask] = "Species-specific"

    # Identify the species containing each species-specific orthogroup
    species_specific_owner = {}

    for orthogroup in counts.index:

        if species_specific_mask.loc[orthogroup]:

            owner = counts.columns[
                counts.loc[orthogroup].gt(0)
            ][0]

            species_specific_owner[orthogroup] = owner

        else:
            species_specific_owner[orthogroup] = ""

    summary = pd.DataFrame({
        "Orthogroup": counts.index,
        "Species_prevalence": Species_prevalence.values,
        "Category": categories.values,
        "Species_specific_in": [
            species_specific_owner[og]
            for og in counts.index
        ]
    })

    # Category totals
    category_summary = pd.DataFrame({
        "Category": [
            "Core",
            "Accessory",
            "Species-specific"
        ],
        "Number_of_orthogroups": [
            int(core_mask.sum()),
            int(accessory_mask.sum()),
            int(species_specific_mask.sum())
        ]
    })

    category_summary["Percentage"] = (
        category_summary["Number_of_orthogroups"]
        / len(counts)
        * 100
    )

    # Species-specific orthogroup counts per species
    specific_counts = (
        pd.Series(species_specific_owner)
        .replace("", np.nan)
        .dropna()
        .value_counts()
        .reindex(counts.columns, fill_value=0)
    )

    specific_summary = pd.DataFrame({
        "Species": counts.columns,
        "Species_specific_orthogroups": [
            int(specific_counts[species])
            for species in counts.columns
        ]
    })

    return (
        presence,
        summary,
        category_summary,
        specific_summary
    )


def calculate_copy_number_variation(counts):
    print("\nCalculating copy-number variation...")
    prevalence = counts.gt(0).sum(axis=1)
    total_species = counts.shape[1]
    prevalence_percentage = (prevalence / total_species) * 100

    mean_all = counts.mean(axis=1)
    sd_all = counts.std(axis=1, ddof=0)
    cv_all = sd_all / mean_all.replace(0, np.nan)
    present_counts = counts.where(counts > 0)
    total_copies = counts.sum(axis=1)

    mean_present = present_counts.mean(axis=1)
    sd_present = present_counts.std(
        axis=1,
        ddof=0
    )

    cv_present = (
        sd_present /
        mean_present.replace(0, np.nan)
    )
    cv_present = cv_present.where(prevalence >= 2)

    variation = pd.DataFrame({
        "Orthogroup": counts.index,
        "Species_prevalence": prevalence,
        "Species_prevalence_percentage": prevalence_percentage,
        "Total_protein_copies": total_copies,
        "Mean_copy_all_species": mean_all,
        "CV_all_species": cv_all,
        "Mean_copy_present_species": mean_present,
        "SD_present_species": sd_present,
        "CV_present_species": cv_present,
        "Minimum_copy_number": counts.min(axis=1),
        "Maximum_copy_number": counts.max(axis=1),
        "Copy_number_range": (
            counts.max(axis=1) - counts.min(axis=1)
        )
    })
    variation = variation.sort_values(
        by=["CV_present_species", "Species_prevalence"],
        ascending=[False, False],
        na_position="last"
    )

    return variation


def calculate_species_summary(counts):

    print("\nCalculating species-level statistics...")

    species_summary = pd.DataFrame({
        "Species": counts.columns,
        "Total_protein_copies": counts.sum(axis=0).values,
        "Orthogroups_present": counts.gt(0).sum(axis=0).values,
        "Orthogroups_absent": counts.eq(0).sum(axis=0).values,
        "Mean_copy_number_per_present_orthogroup": [
            counts.loc[counts[species] > 0, species].mean()
            for species in counts.columns
        ]
    })

    return species_summary

def save_tables(
    output_dir,
    counts,
    presence,
    summary,
    category_summary,
    specific_summary,
    variation,
    species_summary
):

    tables_dir = output_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)

    print("\nSaving analysis tables...")

    counts.to_csv(
        tables_dir / "orthogroup_gene_counts.csv"
    )

    presence.to_csv(
        tables_dir / "orthogroup_presence_absence.csv"
    )

    summary.to_csv(
        tables_dir / "orthogroup_classification.csv",
        index=False
    )

    category_summary.to_csv(
        tables_dir / "orthogroup_category_summary.csv",
        index=False
    )

    specific_summary.to_csv(
        tables_dir / "species_specific_orthogroups.csv",
        index=False
    )

    variation.to_csv(
        tables_dir / "copy_number_variation.csv",
        index=False
    )

    species_summary.to_csv(
        tables_dir / "species_level_summary.csv",
        index=False
    )

def save_figure(fig, figure_dir, filename):

    fig.savefig(
        figure_dir / f"{filename}.png",
        dpi=DPI,
        bbox_inches="tight"
    )

    fig.savefig(
        figure_dir / f"{filename}.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

def plot_category_distribution(category_summary, figure_dir):

    fig, ax = plt.subplots(figsize=(8, 5))

    sns.barplot(
        data=category_summary,
        x="Category",
        y="Number_of_orthogroups",
        hue="Category",
        legend=False,
        ax=ax
    )

    ax.set_title(
        "Distribution of Orthogroup Categories",
        fontweight="bold"
    )

    ax.set_xlabel("Orthogroup category")
    ax.set_ylabel("Number of orthogroups")

    for container in ax.containers:
        ax.bar_label(container, fmt="%d", padding=3)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "orthogroup_category_distribution"
    )

def plot_species_specific(
    specific_summary,
    figure_dir
):

    plot_data = specific_summary.sort_values(
        "Species_specific_orthogroups",
        ascending=False
    )

    fig, ax = plt.subplots(figsize=(11, 6))

    sns.barplot(
        data=plot_data,
        x="Species",
        y="Species_specific_orthogroups",
        hue="Species",
        legend=False,
        ax=ax
    )

    ax.set_title(
        "Species-Specific Orthogroups",
        fontweight="bold"
    )

    ax.set_xlabel("Bacterial species")
    ax.set_ylabel("Number of species-specific orthogroups")

    ax.tick_params(
        axis="x",
        labelrotation=45
    )

    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "species_specific_orthogroups"
    )

def plot_prevalence_distribution(summary, figure_dir):

    prevalence_counts = (
        summary["Species_prevalence"]
        .value_counts()
        .sort_index()
    )

    fig, ax = plt.subplots(figsize=(9, 5))

    sns.barplot(
        x=prevalence_counts.index,
        y=prevalence_counts.values,
        color="steelblue",
        ax=ax
    )

    ax.set_title(
        "Orthogroup Prevalence Across Bacterial Species",
        fontweight="bold"
    )

    ax.set_xlabel("Number of species containing an orthogroup")
    ax.set_ylabel("Number of orthogroups")

    ax.set_xticks(
        range(len(prevalence_counts)),
        labels=prevalence_counts.index
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "orthogroup_prevalence_distribution"
    )

def plot_copy_number_variation(variation, figure_dir):

    valid_cv = variation[
        np.isfinite(variation["CV_present_species"])
    ]["CV_present_species"]

    fig, ax = plt.subplots(figsize=(9, 5))

    sns.histplot(
        valid_cv,
        bins=30,
        kde=True,
        ax=ax
    )

    ax.set_title(
        "Distribution of Orthogroup Copy-Number Variation",
        fontweight="bold"
    )

    ax.set_xlabel("Coefficient of variation")
    ax.set_ylabel("Number of orthogroups")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "copy_number_variation_distribution"
    )

def plot_variable_orthogroups(
    counts,
    variation,
    figure_dir
):

    selected = variation.dropna(
        subset=["CV_present_species"]
    ).head(TOP_VARIABLE_ORTHOGROUPS)

    if selected.empty:
        print("No variable orthogroups available for heatmap.")
        return

    selected_ids = selected["Orthogroup"].tolist()

    heatmap_data = counts.loc[selected_ids]

    # Log transformation improves visual comparison
    transformed = np.log1p(heatmap_data)

    fig_height = max(8, len(selected_ids) * 0.23)

    fig, ax = plt.subplots(
        figsize=(12, fig_height)
    )

    sns.heatmap(
        transformed,
        cmap="viridis",
        linewidths=0.1,
        linecolor="white",
        cbar_kws={
            "label": "log(1 + protein copy number)"
        },
        ax=ax
    )

    ax.set_title(
        f"Top {len(selected_ids)} Orthogroups by Copy-Number Variation",
        fontweight="bold"
    )

    ax.set_xlabel("Bacterial species")
    ax.set_ylabel("Orthogroup")

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "top_variable_orthogroups_heatmap"
    )

def plot_species_orthogroup_counts(
    species_summary,
    figure_dir
):

    fig, ax = plt.subplots(figsize=(11, 6))

    sns.barplot(
        data=species_summary,
        x="Species",
        y="Orthogroups_present",
        hue="Species",
        legend=False,
        ax=ax
    )

    ax.set_title(
        "Number of Orthogroups Present in Each Species",
        fontweight="bold"
    )

    ax.set_xlabel("Bacterial species")
    ax.set_ylabel("Number of orthogroups")

    ax.tick_params(
        axis="x",
        labelrotation=45
    )

    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    save_figure(
        fig,
        figure_dir,
        "orthogroups_per_species"
    )

def write_summary(
    output_dir,
    counts,
    category_summary,
    variation,
    species_summary
):

    summary_file = output_dir / "analysis_summary.txt"

    with open(summary_file, "w", encoding="utf-8") as file:

        file.write("ORTHOGROUP DISTRIBUTION ANALYSIS\n")

        file.write(
            f"Number of species: {counts.shape[1]}\n"
        )

        file.write(
            f"Total orthogroups: {counts.shape[0]}\n\n"
        )

        file.write("ORTHOGROUP CATEGORIES\n")

        for _, row in category_summary.iterrows():

            file.write(
                f"{row['Category']}: "
                f"{row['Number_of_orthogroups']} "
                f"({row['Percentage']:.2f}%)\n"
            )

        file.write("\nCV_present_species\n")
        valid_cv = variation["CV_present_species"].dropna()
        file.write(
            f"Mean CV: "
            f"{valid_cv.mean():.4f}\n"
        )

        file.write(
            f"Median CV: "
            f"{valid_cv.median():.4f}\n"
        )

        file.write("\nSPECIES-LEVEL SUMMARY\n")

        file.write(
            species_summary.to_string(index=False)
        )

        file.write("\n")

def main():

    parser = argparse.ArgumentParser(
        description="Analyse OrthoFinder orthogroup distribution."
    )

    parser.add_argument(
        "--input",
        help="Path to Orthogroups.GeneCount.tsv"
    )

    parser.add_argument(
        "--search-dir",
        default=str(DEFAULT_SEARCH_DIR),
        help="Directory to search for OrthoFinder results."
    )

    parser.add_argument(
        "--output-dir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory for analysis outputs."
    )

    args = parser.parse_args()

    search_dir = Path(args.search_dir)
    output_dir = Path(args.output_dir)

    figure_dir = output_dir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)

    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("ORTHOGROUP DISTRIBUTION ANALYSIS")
        
        input_file = find_gene_count_file(
            search_dir,
            args.input
        )

        print(f"\nInput file: {input_file}")
        print(f"Output directory: {output_dir}")

        counts = load_gene_count_data(input_file)

        (
            presence,
            summary,
            category_summary,
            specific_summary
        ) = classify_orthogroups(counts)

        variation = calculate_copy_number_variation(
            counts
        )

        species_summary = calculate_species_summary(
            counts
        )

        save_tables(
            output_dir,
            counts,
            presence,
            summary,
            category_summary,
            specific_summary,
            variation,
            species_summary
        )

        print("\nGenerating figures...")

        plot_category_distribution(
            category_summary,
            figure_dir
        )

        plot_species_specific(
            specific_summary,
            figure_dir
        )

        plot_prevalence_distribution(
            summary,
            figure_dir
        )

        plot_copy_number_variation(
            variation,
            figure_dir
        )

        plot_variable_orthogroups(
            counts,
            variation,
            figure_dir
        )

        plot_species_orthogroup_counts(
            species_summary,
            figure_dir
        )

        write_summary(
            output_dir,
            counts,
            category_summary,
            variation,
            species_summary
        )
        print("ANALYSIS COMPLETED SUCCESSFULLY")

        print(f"\nTotal orthogroups: {len(counts)}")
        print(f"Species analysed: {counts.shape[1]}")

        print("\nCategory summary:")
        print(category_summary.to_string(index=False))

        print(f"\nResults saved in: {output_dir}")
        print(f"Figures saved in: {figure_dir}")

    except Exception as error:

        print("\nERROR:", error, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
