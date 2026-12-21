# Protein-Based Comparative Genomics of Bacteria

This project compares the predicted proteomes of ten bacterial reference strains. It retrieves protein sequences from NCBI, validates and summarizes the FASTA files, identifies shared and species-specific orthogroups with OrthoFinder, and generates visual summaries and a species tree.

The analysis is protein-based: it compares predicted proteins and orthogroup membership rather than performing whole-genome nucleotide alignment. The strain names and NCBI assembly accessions used for retrieval are listed in [`data/metadata/dataset_manifest.csv`](data/metadata/dataset_manifest.csv).

## What the pipeline does

1. **Retrieve proteomes** — downloads protein FASTA files for the assemblies in the manifest using NCBI Datasets.
2. **Validate and prepare sequences** — checks for duplicate identifiers, invalid amino-acid symbols, and empty records. Valid proteomes are written as cleaned FASTA files for downstream analysis.
3. **Summarize proteomes** — calculates protein counts and sequence-length statistics, molecular-weight summaries for proteins containing only standard amino acids, and amino-acid composition.
4. **Infer orthogroups** — runs OrthoFinder across the ten prepared proteomes to group proteins by inferred homology.
5. **Analyze orthogroup distribution** — counts orthogroups present in each species and identifies groups shared across all species or specific to one species.
6. **Build visual summaries** — creates bar charts for protein counts and average protein length, an orthogroup gene-count heatmap, and a visualization of the OrthoFinder species tree.

## Requirements

- Python and the packages listed in [`requirements.txt`](requirements.txt)
- NCBI Datasets CLI (`datasets`) and `unzip` for downloading and extracting proteomes
- OrthoFinder for orthogroup inference and species-tree generation
- Bash to run the `.sh` scripts (on Windows, use a Bash environment such as WSL)

The scripts expect to be run from the project checkout and resolve data and output paths relative to their own location.

## Running the pipeline

Run the following from the repository root, in order:

```bash
python -m pip install -r requirements.txt
bash scripts/01_download_proteoms.sh
python scripts/02_protein_proteoms.py
python scripts/03_proteom_statistics.py
bash scripts/04_orthology_analysis.sh
python scripts/05_orthogoup_analysis.py
python scripts/06_phylogeny.py
python scripts/07_visualization.py
```

The download step requires the NCBI Datasets CLI to be available on `PATH`, or Conda with the `comparative_genomics` environment containing that CLI. The OrthoFinder step expects exactly ten `.faa` files in `data/processed/proteomes/`. Steps that summarize orthogroups, build the tree, and draw the heatmap depend on successful OrthoFinder output.

## Project layout

- `data/metadata/` — accession list and dataset manifest
- `data/raw/` — downloaded archives and source protein FASTA files
- `data/processed/proteomes/` — validated proteomes used for comparative analysis
- `scripts/` — download, validation, analysis, phylogeny, and visualization scripts
- `results/validation/` — FASTA validation report
- `results/proteome_statistics/` — per-species protein statistics and amino-acid composition
- `results/orthology/` — OrthoFinder results and orthogroup summaries
- `results/phylogeny/` — exported species tree
- `results/figures/` — generated charts, heatmap, and phylogenetic-tree figure
