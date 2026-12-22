# Protein-Based Comparative Genomics of Bacteria

This project compares the predicted proteomes of ten bacterial reference strains. It retrieves protein sequences from NCBI, validates and summarizes the FASTA files, infers orthogroups with OrthoFinder, analyzes orthogroup prevalence and copy number, and generates visual summaries and a species tree.

The analysis is protein-based: it compares predicted proteins and orthogroup membership rather than performing whole-genome nucleotide alignment. The strain names and NCBI assembly accessions used for retrieval are listed in [`data/metadata/dataset_manifest.csv`](data/metadata/dataset_manifest.csv).

## What the pipeline does

1. **Retrieve proteomes** — downloads protein FASTA files for the assemblies in the manifest using NCBI Datasets.
2. **Validate and prepare sequences** — checks for duplicate identifiers, invalid amino-acid symbols, and empty records. Passing proteomes are written as cleaned FASTA files for downstream analysis.
3. **Summarize proteomes** — calculates protein counts and sequence-length statistics, molecular-weight summaries for proteins containing only standard amino acids, and amino-acid composition.
4. **Infer orthogroups** — runs OrthoFinder across the prepared proteomes to group proteins by inferred homology and infer a species tree.
5. **Summarize orthogroups** — reports orthogroups present in every species, species-specific groups, and per-species group counts.
6. **Build visual summaries** — creates charts for protein counts and average protein length, an orthogroup gene-count heatmap, and a visualization of the species tree.
7. **Analyze orthogroup distribution** — classifies groups as core, accessory, or species-specific and summarizes prevalence and copy-number variation. It also generates tables and figures for these results.
8. **Evaluate outputs** — checks that the expected ten-species inputs and core analysis outputs are present and writes a JSON evaluation report.

## Requirements

- Python and the packages listed in [`requirements.txt`](requirements.txt)
- NCBI Datasets CLI (`datasets`) and `unzip` for downloading and extracting proteomes
- OrthoFinder for orthogroup inference and species-tree generation
- Bash to run the `.sh` scripts (on Windows, use a Bash environment such as WSL)

The scripts expect to be run from the project checkout and resolve data and output paths relative to their own location.

## Running the pipeline

Run the following from the repository root. The evaluation step is last so it checks outputs from the preceding analyses:

```bash
python -m pip install -r requirements.txt
bash scripts/01_download_proteomes.sh
python scripts/02_protein_proteomes.py
python scripts/03_proteome_statistics.py
bash scripts/04_orthology_analysis.sh
python scripts/05_orthogroup_analysis.py
python scripts/06_phylogeny.py
python scripts/07_visualization.py
python scripts/09_orthogroup_distribution_analysis.py
python scripts/08_evaluation.py
```

The download step requires the NCBI Datasets CLI to be available on `PATH`, or Conda with the `comparative_genomics` environment containing that CLI. On Windows, run the shell scripts in a Bash environment such as WSL. The current dataset contains ten assemblies; validation, summary, phylogeny, and orthogroup-analysis steps depend on the corresponding upstream outputs. The orthogroup analyses require successful OrthoFinder output.

The distribution analysis searches `results/orthology/` for `Orthogroups.GeneCount.tsv` and, if multiple runs exist, selects the most recently modified file. To analyze a specific run, pass its file explicitly:

```bash
python scripts/09_orthogroup_distribution_analysis.py --input path/to/Orthogroups.GeneCount.tsv
```

## Project layout

- `data/metadata/` — accession list and dataset manifest
- `data/raw/` — downloaded archives and source protein FASTA files
- `data/processed/proteomes/` — validated proteomes used for comparative analysis
- `scripts/` — download, validation, statistics, orthology, phylogeny, visualization, distribution-analysis, and evaluation scripts
- `results/validation/` — FASTA validation report
- `results/proteome_statistics/` — per-species protein statistics and amino-acid composition
- `results/orthology/` — OrthoFinder runs and shared/species-specific orthogroup summaries
- `results/orthogroup_analysis/` — orthogroup prevalence, category, copy-number tables, figures, and analysis summary
- `results/phylogeny/` — exported species tree
- `results/figures/` — generated charts, heatmap, and phylogenetic-tree figure
- `results/evaluation/` — pipeline completeness report
