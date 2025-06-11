#' output.R - Output and Export Functions
#'
#' Functions to save all results from the analysis pipeline, including annotated data frames,
#' k-mer tables, and other results, to disk in a standardized format (e.g., CSV).
#'
#' The main function, `save_all_outputs()`, writes all major results to the results/ directory.
#' This script is designed to be extended with additional output formats as needed.
#'
#' @section Workflow:
#' 1. Saves the annotated proteome data frame.
#' 2. Saves the unique k-mer table.
#' 3. (Extendable) Saves additional results as needed.
#'
#' @param df_proteome Tibble with proteome data.
#' @param kmer_results List of k-mer analysis results.
#' @param similarity_results List of similarity analysis results.
#' @export
save_all_outputs <- function(df_proteome, kmer_results, similarity_results) {
  write.csv(df_proteome, 'results/protein_charge_pi_annotations.csv', row.names = FALSE)
  write.csv(kmer_results$df_unique, 'results/protein_unique_kmers.csv', row.names = FALSE)
  # Add more outputs as needed
} 