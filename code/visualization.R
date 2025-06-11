#' visualization.R - General Visualization Utilities
#'
#' This script provides general plotting and visualization functions for the proteome analysis pipeline.
#' Functions specific to similarity/distance matrices remain in similarity.R.
#'
#' @author Your Name
#' @date YYYY-MM-DD

#' Generate all main plots for the pipeline
#'
#' @param df_proteome Tibble with proteome data.
#' @param kmer_results List of k-mer analysis results.
#' @param similarity_results List of similarity analysis results.
#' @return NULL
#' @export
generate_all_plots <- function(df_proteome, kmer_results, similarity_results) {
  # Example: plot protein length distribution
  plot_protein_length_distribution(df_proteome)
  # Example: plot minimal unique k-mer length distribution
  plot_min_unique_k_distribution(kmer_results)
  # Example: plot similarity UMAP if available
  if (!is.null(similarity_results$lev_results$similarity)) {
    print(similarity::plot_umap_from_similarity(similarity_results$lev_results$similarity, 
                                                labels = similarity_results$names_sub))
  }
}

#' Plot protein length distribution
#'
#' @param df_proteome Tibble with proteome data.
#' @return ggplot object
plot_protein_length_distribution <- function(df_proteome) {
  require(ggplot2)
  ggplot(df_proteome, aes(x = nchar(sequence))) +
    geom_histogram(bins = 50, fill = "#31a354", color = "white") +
    theme_bw() +
    labs(title = "Protein Length Distribution", x = "Length (aa)", y = "Frequency")
}

#' Plot minimal unique k-mer length distribution
#'
#' @param kmer_results List from kmer_analysis.R
#' @return ggplot object
plot_min_unique_k_distribution <- function(kmer_results) {
  require(ggplot2)
  if (!is.null(kmer_results$min_unique_k)) {
    ggplot(data.frame(min_k = kmer_results$min_unique_k), aes(x = min_k)) +
      geom_histogram(bins = 30, fill = "#756bb1", color = "white") +
      theme_bw() +
      labs(title = "Minimal Unique k-mer Length Distribution", x = "Minimal Unique k", y = "Frequency")
  }
} 