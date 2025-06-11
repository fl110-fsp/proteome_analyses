# Human Proteome Analysis Pipeline

This repository provides a **modular, reproducible, and extensible R pipeline** for comprehensive analysis of the human proteome. The pipeline is designed for large-scale protein informatics, leveraging UniProt, Bioconductor, and other resources, and is organized for clarity, maintainability, and ease of debugging.

## Pipeline Overview

The pipeline performs the following major steps:
1. **Setup:** Ensures all required packages are installed and loaded, and sets up parallelization.
2. **Data Import & Preprocessing:** Loads the human proteome from UniProt FASTA, cleans and deduplicates entries.
3. **Annotation:** Adds gene symbols, Entrez IDs, and other biological metadata (e.g., PFAM, HPA, protein class).
4. **Feature Calculation:** Computes physicochemical features (net charge, isoelectric point, etc.).
5. **K-mer Analysis:** Identifies unique k-mers per protein, builds global k-mer tables, and summarizes k-mer uniqueness.
6. **Similarity Analysis:** Computes pairwise sequence similarity/distance (e.g., Levenshtein), and dimensionality reduction (e.g., UMAP).
7. **Visualization:** Generates and saves plots for k-mer uniqueness, sequence similarity, and more.
8. **Output:** Saves all results (tables, plots, etc.) to disk in a standardized format.

All heavy computation and data wrangling are handled in modular scripts, with `main.R` serving as a clean, high-level wrapper.

---

## Modular Structure

The pipeline is split into the following R scripts, each with detailed Roxygen documentation:

- **main.R**: Orchestrates the entire analysis by sourcing and running each module in order. No heavy computation is performed here.
- **setup.R**: Installs and loads all required packages, sets up parallelization, and ensures a reproducible environment.
- **data_import.R**: Loads, cleans, and deduplicates the human proteome FASTA file. Extracts UniProt accessions, gene symbols, and descriptions.
- **annotation.R**: Annotates the proteome with gene symbols, Entrez IDs, and (optionally) PFAM, HPA, protein class, and other metadata.
- **features.R**: Computes physicochemical features for each protein (e.g., net charge, pI).
- **kmer_analysis.R**: Performs k-mer analysis, including unique k-mer identification and global k-mer table construction.
- **similarity.R**: Computes pairwise similarity/distance matrices (e.g., Levenshtein, Hamming), and supports dimensionality reduction (e.g., UMAP).
- **visualization.R**: Generates and saves all plots (histograms, heatmaps, UMAP, etc.) for the analysis.
- **output.R**: Saves all results (annotated data frames, k-mer tables, plots, etc.) to disk.

Each module is self-contained and can be debugged or extended independently.

---

## Requirements

- R (≥ 4.0 recommended)
- CRAN packages: `httr`, `jsonlite`, `dplyr`, `tidyr`, `ggplot2`, `stringdist`, `readr`, `reshape2`, `R.utils`, `paws`
- Bioconductor packages: `Biostrings`, `Peptides`, `UniProt.ws`, `BiocParallel`, `proxy`, `AnnotationDbi`, `org.Hs.eg.db`
- Internet connection (for package installation and data download)

All dependencies are automatically installed by `setup.R` if missing.

---

## Setup

1. **Clone the repository** and set your working directory to the project root.

2. **Prepare the data:**
   - Download the human proteome FASTA file from UniProt and place it in `data/human_proteome.fasta`.
   - (Optional) Download or prepare any additional annotation files (e.g., PFAM, HPA).

3. **Run the pipeline:**
   - From R:
     ```r
     source("code/main.R")
     ```
   - Or, from the command line:
     ```bash
     Rscript code/main.R
     ```

---

## Usage

- **main.R** is the only script you need to run directly. It will source all other modules and execute the pipeline in logical steps.
- Each module can be run and debugged independently for development or troubleshooting.
- All results (tables, plots, etc.) are saved to the `results/` and `figures/` directories.

---

## Outputs

- `results/protein_charge_pi_annotations.csv`: Annotated proteome data frame (sequence, charge, pI, gene info, etc.)
- `results/protein_unique_kmers.csv`: Table of shortest unique k-mers per protein
- `figures/minimal_unique_kmer_lengths.png`: Histogram of minimal unique k-mer lengths
- `figures/levenshtein_similarity_heatmap.png`: Heatmap of Levenshtein similarity (subset)
- Additional outputs (plots, tables) as the pipeline is extended

---

## Extensibility

- **Add new analyses** by creating new modules and sourcing them in `main.R`.
- **Debug or develop** any step by running the corresponding module independently.
- **Customize annotation** by extending `annotation.R` with new data sources.
- **Add new plots** by extending `visualization.R`.
- **Save new results** by extending `output.R`.

---

## Authorship and Acknowledgments

- Original pipeline, modularization, and Roxygen documentation: Diogo M. Camacho
- Please cite UniProt, Bioconductor, and any other data sources as appropriate.

---

## Questions or Contributions

- For questions, bug reports, or contributions, please open an issue or pull request.
- This pipeline is designed to be collaborative and extensible—contributions are welcome! 