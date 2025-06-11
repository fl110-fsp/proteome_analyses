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


#' UMAP visualization from a similarity matrix (0-1, 1=identical)
#'
#' @param sim_mat Similarity matrix.
#' @param title Plot title.
#' @return ggplot object
plot_umap_from_similarity <- function(sim_mat, title = "UMAP of Levenshtein Similarity") {
  require(umap)
  require(ggplot2)
  dist_mat <- 1 - sim_mat
  umap_result <- umap::umap(as.matrix(dist_mat))
  umap_df <- as.data.frame(umap_result$layout)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  gg <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2)) +
    geom_point(fill = "#3182bd", shape = 21, color = "black", size = 2, alpha = 0.75) +
    theme_minimal() +
    labs(title = title)
  return(gg)
}

#' UMAP visualization from a distance matrix
#'
#' @param dist_mat Distance matrix.
#' @param title Plot title.
#' @return ggplot object
plot_umap_from_distance <- function(dist_mat, title = "UMAP of Levenshtein Distance") {
  require(umap)
  require(ggplot2)
  umap_result <- umap::umap(as.matrix(dist_mat))
  umap_df <- as.data.frame(umap_result$layout)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  gg <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2)) +
    geom_point(fill = "#3182bd", shape = 21, color = "black", size = 2, alpha = 0.75) +
    theme_minimal() +
    labs(title = title)
  return(gg)
}


#' Plot similarities or distances for a single protein against all others
#'
#' @param sim_mat Similarity matrix (0-100 or 0-1)
#' @param protein_id The row/column name of the protein to plot
#' @param similarity Logical: plot similarity (TRUE) or distance (FALSE)
#' @param threshold Numeric: threshold line to draw (e.g., 80 for 80% similarity)
#' @return ggplot object
plot_protein_similarity <- function(sim_mat, protein_id, similarity = TRUE, threshold = 80) {
  require(ggplot2)
  if (!(protein_id %in% rownames(sim_mat))) stop("Protein ID not found in matrix.")
  vals <- sim_mat[protein_id, ]
  df <- data.frame(
    protein = names(vals),
    value = as.numeric(vals)
  )
  # Remove self-comparison
  df <- df[df$protein != protein_id, ]
  ylab <- if (similarity) "Similarity (%)" else "Distance"
  p <- ggplot(df, aes(x = protein, y = value)) +
    geom_point(fill = "#3182bd", shape = 21, color = "black", size = 2, alpha = 0.75) +
    labs(title = paste("Similarity to", protein_id),
         x = "Protein",
         y = ylab) +
    theme_bw() +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid = element_blank()) +
    ylim(0, 100)
  if (similarity) {
    p <- p + geom_hline(yintercept = threshold, linetype = "dashed", color = "red") +
      annotate("text", x = 1, y = threshold, label = paste0(threshold, "%"), vjust = -1, hjust = 0, color = "red")
  }
  return(p)
}

#' Plot distribution of the number of similar proteins per protein, with overlay for a chosen protein
#'
#' @param sim_mat Similarity matrix (0-100)
#' @param threshold Similarity threshold (default 80)
#' @param protein_id Optional: protein to highlight (must be row/col name in sim_mat)
#' @return ggplot object
plot_similar_protein_count_distribution <- function(sim_mat, threshold = 80, protein_id = NULL) {
  # Remove self-similarity by setting diagonal to NA
  diag(sim_mat) <- NA
  # Count number of proteins with similarity >= threshold for each protein
  counts <- apply(sim_mat, 1, function(x) sum(x >= threshold, na.rm = TRUE))
  df <- data.frame(protein = names(counts), count = counts)
  
  require(ggplot2)
  p <- ggplot(df, aes(x = count)) +
    geom_histogram(binwidth = 1, fill = "lightblue", color = "black", alpha = 0.75) +
    labs(title = paste("Distribution of # of proteins with ≥", threshold, "% similarity"),
         x = paste0("# proteins with ≥", threshold, "% similarity"),
         y = "Frequency") +
    theme_minimal()
  
  # Overlay for chosen protein
  if (!is.null(protein_id)) {
    if (!(protein_id %in% df$protein)) stop("protein_id not found in matrix.")
    count_val <- df$count[df$protein == protein_id]
    p <- p +
      geom_vline(xintercept = count_val, color = "red", linetype = "dashed", linewidth = 1) +
      annotate("text", x = count_val, y = max(table(df$count)), 
               label = paste(protein_id, ":", count_val), 
               color = "red", vjust = -0.5, hjust = 0)
  }
  return(p)
}