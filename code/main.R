#' main.R - Human Proteome Analysis Pipeline Wrapper
#'
#' This script orchestrates the modular analysis pipeline for the human proteome.
#' It sources all modules, sets parameters, and runs each step in order.
#' All heavy computation and data wrangling are handled in the sourced scripts.
#'
#' @author Your Name
#' @date YYYY-MM-DD

# 1. Setup
source("setup.R")

# 2. Data Import and Preprocessing
source("data_import.R")
df_proteome <- import_and_clean_proteome(fasta_file = "data/human_proteome.fasta")

# 3. Annotation
source("annotation.R")
df_proteome <- annotate_proteome(df_proteome)

# 4. Feature Calculation
source("features.R")
df_proteome <- add_protein_features(df_proteome)

# 5. K-mer Analysis
source("kmer_analysis.R")
kmer_results <- run_kmer_analysis(df_proteome)

# 6. Similarity Analysis
source("similarity.R")
similarity_results <- run_similarity_analysis(df_proteome)

# 7. Visualization
source("visualization.R")
generate_all_plots(df_proteome, kmer_results, similarity_results)

# 8. Output
source("output.R")
save_all_outputs(df_proteome, kmer_results, similarity_results)




