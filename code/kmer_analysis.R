#' kmer_analysis.R - K-mer Analysis and Uniqueness
#'
#' Functions for analyzing k-mer content in the proteome, including identification of unique k-mers for each protein,
#' global k-mer tables, and summary statistics on k-mer uniqueness.
#'
#' The main function, `run_kmer_analysis()`, computes the shortest unique k-mer for each protein (in a specified range),
#' builds global k-mer tables, and returns results for downstream use.
#'
#' @section Workflow:
#' 1. Builds global k-mer tables for a specified k range (default: 5-30).
#' 2. For each protein, finds the shortest unique k-mer and its length.
#' 3. Returns a list containing the unique k-mer table and the global k-mer tables.
#'
#' @param df_proteome Tibble with proteome data (output of features.R).
#' @return List with unique k-mer table and global k-mer tables.
#' @export
run_kmer_analysis <- function(df_proteome) {
  # Example: unique k-mer per protein (n = 5:30)
  kmers_global <- list()
  for (k in 5:30) {
    kmers_global[[as.character(k)]] <- table(
      unlist(BiocParallel::bplapply(df_proteome$sequence, function(s) {
        n <- nchar(s) - k + 1
        if (n > 0) substring(s, 1:n, seq(k, n + k - 1)) else character(0)
      }, BPPARAM = global_bp_params))
    )
  }
  df_unique <- df_proteome %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      unique_kmer = {
        for (k in 5:30) {
          kmers <- substring(sequence, 1:(nchar(sequence) - k + 1), k:nchar(sequence))
          idx <- which(kmers_global[[as.character(k)]][kmers] == 1)
          if (length(idx)) return(kmers[idx[1]])
        }
        NA_character_
      },
      k_len = nchar(unique_kmer)
    ) %>% dplyr::ungroup()
  return(list(df_unique = df_unique, kmers_global = kmers_global))
} 