# Protein-Based Comparative Genomics of Bacteria

This project compares the predicted proteomes of ten bacterial reference strains. It retrieves protein sequences from NCBI, validates and summarizes the FASTA files, infers orthogroups with OrthoFinder, analyzes orthogroup prevalence and copy number, and generates visual summaries and a species tree.

The analysis is protein-based: it compares predicted proteins and orthogroup membership rather than performing whole-genome nucleotide alignment. The strain names and NCBI assembly accessions used for retrieval are listed in [`data/metadata/dataset_manifest.csv`](data/metadata/dataset_manifest.csv).

## What the pipeline does

1. **Validate the dataset manifest:** checks the required manifest fields, assembly accessions, and expected ten-species dataset.
2. **Retrieve proteomes:** downloads protein FASTA files for the assemblies in the manifest using NCBI Datasets.
3. **Validate and prepare sequences:** checks downloaded and processed FASTA inputs, including duplicate identifiers, invalid amino-acid symbols, and empty records. Passing proteomes are written as cleaned FASTA files for downstream analysis.
4. **Summarize proteomes:** calculates protein counts and sequence-length statistics, molecular-weight summaries for proteins containing only standard amino acids, and amino-acid composition.
5. **Infer orthogroups:** runs OrthoFinder across the prepared proteomes to group proteins by inferred homology and infer a species tree.
6. **Summarize orthogroups:** reports orthogroups present in every species, species-specific groups, and per-species group counts.
7. **Build visual summaries:** creates charts for protein counts and average protein length, an orthogroup gene-count heatmap, and a visualization of the species tree.
8. **Analyze orthogroup distribution:** classifies groups as core, accessory, or species-specific and summarizes prevalence and copy-number variation. It also generates tables and figures for these results.
9. **Evaluate outputs:** checks for expected input and analysis outputs and writes a JSON evaluation report.

## Requirements

- Python and the packages listed in [`requirements.txt`](requirements.txt)
- NCBI Datasets CLI (`datasets`) and `unzip` for downloading and extracting proteomes
- OrthoFinder for orthogroup inference and species-tree generation
- Bash to run the shell scripts (on Windows, use a Bash environment such as WSL)

### Versions used
Dependencies, tools and their versions reported by the `comparative_genomics` environment and its Bash environment:
**Python** 3.12.16,
**Biopython** 1.88,
**NumPy** 2.5.5,
**pandas** 3.1.2,
**Matplotlib** 3.11.2,
**seaborn** 0.13.2,
**PyYAML** 6.0.3,
**NCBI Datasets CLI** 18.42.0,
**OrthoFinder** 3.2,
**Bash** 5.3.9,
**UnZip** 6.00,

These are the versions in the environment used for the pipeline; `requirements.txt` does not pin package versions, so a fresh install may resolve different versions.

The scripts expect to be run from the project checkout and resolve data and output paths relative to their own location.

## Running the pipeline

Install the Python dependencies, then run the pipeline from the repository root:

```bash
python -m pip install -r requirements.txt
bash run_pipeline.sh
```

The runner executes the workflow in order: manifest validation, download, raw-input validation, proteome processing, processed-input validation, statistics, OrthoFinder, orthogroup analysis, phylogeny, visualization, orthogroup distribution analysis, and pipeline evaluation. It writes a timestamped log to `logs/`. To run only the evaluation again after changing or restoring outputs, use:

```bash
python scripts/09_evaluation.py
```

The download step requires the NCBI Datasets CLI to be available on `PATH`, or Conda with the `comparative_genomics` environment containing that CLI. On Windows, run the shell scripts in a Bash environment such as WSL. The orthogroup analyses require successful OrthoFinder output.

To run a specific manifest, raw-input, or processed-input validation checkpoint:

```bash
python scripts/00_check_input.py --stage manifest
python scripts/00_check_input.py --stage raw
python scripts/00_check_input.py --stage processed
```

The distribution analysis searches `results/orthology/` for `Orthogroups.GeneCount.tsv` and, if multiple runs exist, selects the most recently modified file. To analyze a specific run, pass its file explicitly:

```bash
python scripts/08_orthogroup_distribution_analysis.py --input path/to/Orthogroups.GeneCount.tsv
```

## Results and repository updates

- Validation checkpoints write reports under `results/validation/`, including raw and processed input checks and the consolidated validation report.
- Proteome summaries and amino-acid composition are written to `results/proteome_statistics/`.
- OrthoFinder runs and shared/species-specific orthogroup summaries are stored under `results/orthology/`.
- Orthogroup distribution results are organized under `results/orthogroup_distribution_analysis/`, with an analysis summary, CSV tables, and generated figures.
- Phylogeny outputs are stored under `results/phylogeny/`; general visualization outputs are under `results/figures/`.
- The final evaluation stage writes `results/evaluation/evaluation_report.json`; it can also be run on its own with `python scripts/09_evaluation.py`.
- Pipeline run logs are written under `logs/`. Generated raw and processed proteome data are excluded from version control.

## Project layout

- `config/` — pipeline configuration
- `data/metadata/` — accession list and dataset manifest
- `data/raw/` — downloaded archives and source protein FASTA files
- `data/processed/proteomes/` — validated proteomes used for comparative analysis
- `scripts/` — validation, download, statistics, orthology, phylogeny, visualization, distribution-analysis, and evaluation scripts
- `results/validation/` — input and FASTA validation reports
- `results/proteome_statistics/` — per-species protein statistics and amino-acid composition
- `results/orthology/` — OrthoFinder runs and orthogroup summaries
- `results/orthogroup_distribution_analysis/` — distribution-analysis tables, figures, and summary
- `results/phylogeny/` — exported species tree
- `results/figures/` — generated charts, heatmap, and phylogenetic-tree figure
- `results/evaluation/` — pipeline completeness report
- `logs/` — timestamped pipeline logs
