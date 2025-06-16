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
  
  ggplot(df_proteome, aes(x = nchar(sequence))) +
    geom_histogram(bins = 100, fill = "lightgreen", color = "black", alpha = 0.75) +
    theme_bw() +
    labs(title = "Protein Length Distribution", x = "Length (aa)", y = "Frequency")
}


#' Plot protein net charge distribution
#'
#' @param df_proteome Tibble with proteome data.
#' @return ggplot object
plot_protein_charge_distribution <- function(df_proteome) {
  
  ggplot(df_proteome, aes(x = net_charge)) +
    geom_histogram(bins = 100, fill = "lightblue", color = "black", alpha = 0.75) +
    theme_bw() +
    labs(title = "Protein Net Charge Distribution", x = "Net charge", y = "Frequency")
}


#' Plot protein net charge distribution
#'
#' @param df_proteome Tibble with proteome data.
#' @return ggplot object
plot_protein_pi_distribution <- function(df_proteome) {
  
  ggplot(df_proteome, aes(x = pI)) +
    geom_histogram(bins = 100, fill = "salmon", color = "black", alpha = 0.75) +
    theme_bw() +
    labs(title = "Protein pI Distribution", x = "Isoelectric point", y = "Frequency")
}


prot_stats_plot <- function(df_proteome) {
  
  p1 <- plot_protein_length_distribution(df_proteome = df_proteome)
  p2 <- plot_protein_charge_distribution(df_proteome = df_proteome)
  p3 <- plot_protein_pi_distribution(df_proteome = df_proteome)
  
  p4 <- p1 + p2 + p3
  
  return(p4)
  
}


#' Plot minimal unique k-mer length distribution
#'
#' @param kmer_results List from kmer_analysis.R
#' @return ggplot object
plot_min_unique_k_distribution <- function(kmer_results) {
  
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

  dist_mat <- 1 - sim_mat

  # custom_config <- umap::umap.defaults
  # custom_config$n_neighbors <- 30
  # custom_config$min_dist <- 0.05

  umap_result <- umap::umap(as.matrix(dist_mat), config = custom_config, method = "naive")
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

#' Plot clustered heatmap of a similarity matrix with dendrograms
#'
#' @param sim_mat Similarity matrix (square, row/col names = protein IDs)
#' @param scale_values Logical: scale similarity values to 0-1 (default: FALSE)
#' @param show_rownames Logical: show row names (default: FALSE)
#' @param show_colnames Logical: show column names (default: FALSE)
#' @param clustering_method Clustering method for dendrogram (default: "complete")
#' @param color_palette Color palette for heatmap (default: viridis)
#' @return pheatmap object
#' @export
plot_similarity_heatmap <- function(
  sim_mat,
  scale_values = FALSE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  clustering_method = "complete",
  color_palette = viridis::viridis(100)
) {

  mat <- as.matrix(sim_mat)
  if (scale_values) {
    mat <- (mat - min(mat, na.rm = TRUE)) / (max(mat, na.rm = TRUE) - min(mat, na.rm = TRUE))
  }
  pheatmap::pheatmap(
    mat,
    color = color_palette,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_method = clustering_method,
    show_rownames = show_rownames,
    show_colnames = show_colnames,
    border_color = NA,
    main = "Clustered Similarity Heatmap"
  )
}