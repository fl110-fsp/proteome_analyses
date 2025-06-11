#' similarity.R - Similarity and Distance Analysis
#'
#' This script provides functions for computing pairwise similarity and distance matrices between protein sequences,
#' including Levenshtein (edit) distance, Hamming distance, and dimensionality reduction (e.g., UMAP).
#' It also provides visualization utilities for distance and similarity matrices.
#'
#' @param df_proteome Tibble with proteome data.
#' @return List of similarity analysis results.
#' @export

#' Compute all-vs-all Hamming distance (only for equal-length sequences)
#'
#' @param seqs Character vector of protein sequences.
#' @param names Optional vector of sequence names.
#' @return Matrix of Hamming distances.
pairwise_hamming <- function(seqs, names = NULL) {
  n <- length(seqs)
  mat <- matrix(NA, n, n)
  pb <- utils::txtProgressBar(min = 0, max = n, style = 3, title = "Hamming Distance")
  start_time <- Sys.time()
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (nchar(seqs[i]) == nchar(seqs[j])) {
        mat[i, j] <- stringdist::stringdist(seqs[i], seqs[j], method = "hamming")
      } else {
        mat[i, j] <- NA
      }
    }
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    avg_time <- elapsed / i
    remaining <- avg_time * (n - i)
    msg <- sprintf(" | Elapsed: %.1fs | Remaining: %.1fs", elapsed, remaining)
    utils::setTxtProgressBar(pb, i, title = paste0("Hamming Distance", msg))
  }
  close(pb)
  if (!is.null(names)) {
    rownames(mat) <- colnames(mat) <- names
  }
  return(mat)
}

#' Compute all-vs-all Levenshtein (edit) distance and normalized similarity
#'
#' @param seqs Character vector of protein sequences.
#' @param names Optional vector of sequence names.
#' @return List with distance and similarity matrices.
pairwise_levenshtein_similarity <- function(seqs, names = NULL) {
  n <- length(seqs)
  dist_mat <- matrix(NA, n, n)
  pb <- utils::txtProgressBar(min = 0, max = n, style = 3, title = "Levenshtein Distance")
  start_time <- Sys.time()
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      dist_mat[i, j] <- stringdist::stringdist(seqs[i], seqs[j], method = "lv")
    }
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
    avg_time <- elapsed / i
    remaining <- avg_time * (n - i)
    msg <- sprintf(" | Elapsed: %.1fs | Remaining: %.1fs", elapsed, remaining)
    utils::setTxtProgressBar(pb, i, title = paste0("Levenshtein Distance", msg))
  }
  close(pb)
  if (!is.null(names)) {
    rownames(dist_mat) <- colnames(dist_mat) <- names
  }
  len_mat <- outer(nchar(seqs), nchar(seqs), pmax)
  sim_mat <- 1 - (dist_mat / len_mat)
  if (!is.null(names)) {
    rownames(sim_mat) <- colnames(sim_mat) <- names
  }
  return(list(distance = dist_mat, similarity = sim_mat))
}

#' Plot a heatmap of a distance matrix
#'
#' @param dist_mat Matrix of distances.
#' @param title Plot title.
#' @return ggplot object
plot_distance_heatmap <- function(dist_mat, title = "Distance Matrix Heatmap") {
  require(ggplot2)
  require(reshape2)
  df <- reshape2::melt(dist_mat)
  ggplot(df, aes(x = Var1, y = Var2, fill = value)) +
    geom_tile() +
    scale_fill_viridis_c(na.value = "white") +
    theme_minimal() +
    labs(title = title, x = "Protein", y = "Protein", fill = "Distance") +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank())
}

#' Plot a heatmap of a similarity matrix
#'
#' @param sim_mat Matrix of similarities (0-1).
#' @param title Plot title.
#' @return ggplot object
plot_similarity_heatmap <- function(sim_mat, title = "Levenshtein Similarity Heatmap") {
  require(ggplot2)
  require(reshape2)
  df <- reshape2::melt(sim_mat)
  ggplot(df, aes(x = Var1, y = Var2, fill = value)) +
    geom_tile() +
    scale_fill_viridis_c(na.value = "white", limits = c(0, 1)) +
    theme_minimal() +
    labs(title = title, x = "Protein", y = "Protein", fill = "Similarity") +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank())
}

#' Plot the distribution of pairwise distances
#'
#' @param dist_mat Matrix of distances.
#' @param title Plot title.
#' @return ggplot object
plot_distance_distribution <- function(dist_mat, title = "Pairwise Distance Distribution") {
  require(ggplot2)
  vals <- as.vector(dist_mat)
  vals <- vals[!is.na(vals) & vals != 0] # remove NA and self-distances
  ggplot(data.frame(distance = vals), aes(x = distance)) +
    geom_histogram(bins = 50, fill = "#3182bd", color = "white") +
    theme_bw() +
    labs(title = title, x = "Distance", y = "Frequency")
}

#' UMAP visualization from a similarity matrix (0-1, 1=identical)
#'
#' @param sim_mat Similarity matrix.
#' @param labels Optional vector of labels.
#' @param title Plot title.
#' @return ggplot object
plot_umap_from_similarity <- function(sim_mat, labels = NULL, title = "UMAP of Levenshtein Similarity") {
  require(umap)
  require(ggplot2)
  dist_mat <- 1 - sim_mat
  umap_result <- umap::umap(as.matrix(dist_mat))
  umap_df <- as.data.frame(umap_result$layout)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  if (!is.null(labels)) umap_df$label <- labels
  gg <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, label = label)) +
    geom_point(color = "#3182bd") +
    theme_minimal() +
    labs(title = title)
  return(gg)
}

#' UMAP visualization from a distance matrix
#'
#' @param dist_mat Distance matrix.
#' @param labels Optional vector of labels.
#' @param title Plot title.
#' @return ggplot object
plot_umap_from_distance <- function(dist_mat, labels = NULL, title = "UMAP of Levenshtein Distance") {
  require(umap)
  require(ggplot2)
  umap_result <- umap::umap(as.matrix(dist_mat))
  umap_df <- as.data.frame(umap_result$layout)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  if (!is.null(labels)) umap_df$label <- labels
  gg <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, label = label)) +
    geom_point(color = "#3182bd") +
    theme_minimal() +
    labs(title = title)
  return(gg)
}

#' High-level similarity analysis function
#'
#' @param df_proteome Tibble with proteome data.
#' @return List of similarity analysis results.
#' @export
run_similarity_analysis <- function(df_proteome) {
  idx <- sample(seq_along(df_proteome$sequence), min(100, nrow(df_proteome)))
  seqs_sub <- df_proteome$sequence[idx]
  names_sub <- df_proteome$official_symbol[idx]
  lev_results <- pairwise_levenshtein_similarity(seqs_sub, names_sub)
  return(list(lev_results = lev_results, idx = idx, names_sub = names_sub))
}

#' Export protein sequences to FASTA for MMseqs2
#'
#' @param df_proteome Tibble with at least columns 'official_symbol' and 'sequence'.
#' @param fasta_file Output FASTA file path.
#' @return Path to written FASTA file.
#' @export
export_proteome_to_fasta <- function(df_proteome, fasta_file) {
  con <- file(fasta_file, open = "wt")
  for (i in seq_len(nrow(df_proteome))) {
    cat(">", df_proteome$official_symbol[i], "\n", df_proteome$sequence[i], "\n", sep = "", file = con)
  }
  close(con)
  return(fasta_file)
}

#' Run MMseqs2 all-vs-all search
#'
#' @param fasta_file Path to input FASTA file.
#' @param out_dir Output directory for MMseqs2 files.
#' @param threads Number of threads to use.
#' @param tmp_dir Temporary directory for MMseqs2.
#' @param mmseqs Path to mmseqs binary (default 'mmseqs').
#' @return Path to tabular results file.
#' @export
run_mmseqs2_all_vs_all <- function(fasta_file, out_dir = "mmseqs2_out", threads = 4, tmp_dir = "mmseqs2_tmp", mmseqs = "mmseqs") {
  dir.create(out_dir, showWarnings = FALSE)
  dir.create(tmp_dir, showWarnings = FALSE)
  db_path <- file.path(out_dir, "inputDB")
  res_path <- file.path(out_dir, "resultDB")
  tsv_path <- file.path(out_dir, "results.tsv")
  # Create DB
  system2(mmseqs, c("createdb", fasta_file, db_path))
  # All-vs-all search
  system2(mmseqs, c("search", db_path, db_path, res_path, tmp_dir, "--threads", threads))
  # Convert to tabular
  system2(mmseqs, c("convertalis", db_path, db_path, res_path, tsv_path, "--format-output", "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"))
  return(tsv_path)
}

#' Parse MMseqs2 tabular output to similarity/distance matrix
#'
#' @param tsv_file Path to MMseqs2 results.tsv file.
#' @param ids Character vector of sequence IDs (row/col names).
#' @param score_col Column name for similarity (e.g., 'pident' for percent identity).
#' @return Matrix of similarity (or distance) values.
#' @export
parse_mmseqs2_matrix <- function(tsv_file, ids, score_col = "pident") {
  require(data.table)
  dt <- data.table::fread(tsv_file, header = FALSE)
  colnames(dt) <- c("query", "target", "pident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend", "evalue", "bits")
  mat <- matrix(NA, length(ids), length(ids), dimnames = list(ids, ids))
  for (i in seq_len(nrow(dt))) {
    q <- dt$query[i]
    t <- dt$target[i]
    val <- dt[[score_col]][i]
    mat[q, t] <- val
  }
  diag(mat) <- 100 # self-identity
  return(mat)
}

#' High-level wrapper: MMseqs2 all-vs-all similarity workflow
#'
#' @param df_proteome Tibble with proteome data.
#' @param out_dir Output directory for MMseqs2 files.
#' @param threads Number of threads to use.
#' @param tmp_dir Temporary directory for MMseqs2.
#' @param mmseqs Path to mmseqs binary (default 'mmseqs').
#' @return List with similarity matrix and file paths.
#' @export
run_mmseqs2_similarity_workflow <- function(df_proteome, out_dir = "mmseqs2_out", threads = 4, tmp_dir = "mmseqs2_tmp", mmseqs = "mmseqs") {
  fasta_file <- file.path(out_dir, "input.fasta")
  export_proteome_to_fasta(df_proteome, fasta_file)
  tsv_file <- run_mmseqs2_all_vs_all(fasta_file, out_dir, threads, tmp_dir, mmseqs)
  ids <- df_proteome$official_symbol
  sim_mat <- parse_mmseqs2_matrix(tsv_file, ids)
  return(list(similarity = sim_mat, fasta_file = fasta_file, tsv_file = tsv_file))
}

#' Parse MMseqs2 results and filter out self-hits
#'
#' @param tsv_path Path to MMseqs2 results.tsv file.
#' @return Filtered data.frame of MMseqs2 results.
#' @export
parse_mmseqs2_results <- function(tsv_path) {
  # Read the MMseqs2 result table
  mmseqs_results <- read.table(tsv_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(mmseqs_results) <- c("query", "target", "pident", "alnlen", "mismatch", "gapopen",
                                "qstart", "qend", "tstart", "tend", "evalue", "bits")
  # Filter out self-hits (where query == target)
  mmseqs_results <- mmseqs_results[mmseqs_results$query != mmseqs_results$target, ]
  return(mmseqs_results)
}

#' Convert MMseqs2 filtered results to a similarity matrix
#'
#' @param mmseqs_df Data.frame from parse_mmseqs2_results
#' @param ids Character vector of all protein IDs (row/col names)
#' @param score_col Column name for similarity (default 'pident')
#' @return Matrix of similarity values (0-100)
mmseqs2_results_to_matrix <- function(mmseqs_df, ids, score_col = "pident") {
  mat <- matrix(NA, length(ids), length(ids), dimnames = list(ids, ids))
  n <- nrow(mmseqs_df)
  pb <- utils::txtProgressBar(min = 0, max = n, style = 3, title = "Filling similarity matrix")
  for (i in seq_len(n)) {
    q <- mmseqs_df$query[i]
    t <- mmseqs_df$target[i]
    val <- mmseqs_df[[score_col]][i]
    mat[q, t] <- val
    if (i %% 1000 == 0 || i == n) utils::setTxtProgressBar(pb, i)
  }
  close(pb)
  diag(mat) <- 100 # self-identity
  return(mat)
}

#' Usage notes:
#' - MMseqs2 must be installed and available in your PATH, or provide the full path to the binary.
#' - This workflow is recommended for large proteomes (thousands of proteins or more).
#' - The similarity matrix is percent identity (0-100). You can convert to distance as 1 - (sim/100).
#' - For more options, see MMseqs2 documentation: https://mmseqs.com/ 

# Example usage:
filtered_results <- parse_mmseqs2_results("mmseqs_result.tsv")
ids <- unique(c(filtered_results$query, filtered_results$target))
sim_mat <- mmseqs2_results_to_matrix(filtered_results, ids)

# If you want a distance matrix for UMAP:
dist_mat <- 1 - (sim_mat / 100)

# Now use your UMAP plotting function:
plot_umap_from_similarity(sim_mat)
# or
plot_umap_from_distance(dist_mat) 