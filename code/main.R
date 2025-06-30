#' main.R - Human Proteome Analysis Pipeline Wrapper
#'
#' This script orchestrates the modular analysis pipeline for the human proteome.
#' It sources all modules, sets parameters, and runs each step in order.
#' All heavy computation and data wrangling are handled in the sourced scripts.
#'
#' @author Your Name
#' @date YYYY-MM-DD

# 1. Setup
source("code/setup.R")

# 2. Data Import and Preprocessing
source("code/data_import.R")
# df_proteome <- import_and_clean_proteome(fasta_file = "data/human_proteome.fasta")
load("data/proteome_data.RData")

# 3. Annotation
source("code/annotation.R")
df_proteome <- annotate_proteome(df_proteome)

# 4. Feature Calculation
source("code/features.R")
df_proteome <- add_protein_features(df_proteome)

# 5. K-mer Analysis
source("code/kmer_analysis.R")
kmer_results <- run_kmer_analysis(df_proteome)

# 6. Similarity Analysis
source("code/similarity.R")
similarity_results <- run_similarity_analysis(df_proteome)

# 7. Visualization
source("code/visualization.R")
# generate_all_plots(df_proteome, kmer_results, similarity_results)
prot_stats_plot(df_proteome)
# plot_similar_protein_count_distribution(sim_mat = similarity_results)

df_proteome %>% 
  dplyr::left_join(., x, by = c("official_symbol" = "gene")) %>% 
  dplyr::filter(., !is.na(location)) %>% 
  ggplot(aes(x = pI)) + 
  geom_histogram(binwidth = 1, bins = 50, color = "black") + 
  facet_wrap(. ~ location)

df_proteome %>% 
  dplyr::left_join(., x, by = c("official_symbol" = "gene")) %>% 
  dplyr::filter(., !is.na(location)) %>% 
  ggplot(aes(x = pI, fill = predicted_secreted)) + 
  geom_histogram(binwidth = 1, bins = 50, color = "black") + 
  facet_wrap(. ~ predicted_secreted)


# 8. Output
source("output.R")
save_all_outputs(df_proteome, kmer_results, similarity_results)

