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

#' Find minimal set of k-mers that uniquely identify each protein
#' 
#' This function finds the smallest set of k-mers that can distinguish between all proteins.
#' It uses a greedy approach to select the most discriminative k-mers first.
#' 
#' @param protein_sequences Named character vector of protein sequences
#' @param k Length of k-mers (default: 5)
#' @param max_kmers_per_protein Maximum number of k-mers to return per protein (default: 10)
#' @param min_frequency Minimum frequency of k-mer across all proteins (default: 1)
#' @param max_frequency Maximum frequency of k-mer across all proteins (default: Inf)
#' @return List with:
#'   - unique_kmers: Data frame with protein, kmer, and position information
#'   - kmer_matrix: Binary matrix showing which proteins contain which k-mers
#'   - coverage_stats: Statistics about k-mer coverage
find_unique_protein_kmers <- function(protein_sequences, k = 5, max_kmers_per_protein = 10, 
                                    min_frequency = 1, max_frequency = Inf) {
  
  cat("Finding unique k-mers for", length(protein_sequences), "proteins...\n")
  
  # Extract all k-mers from all proteins
  all_kmers <- extract_all_kmers(protein_sequences, k)
  
  # Filter k-mers by frequency
  kmer_freq <- table(all_kmers$kmer)
  valid_kmers <- names(kmer_freq)[kmer_freq >= min_frequency & kmer_freq <= max_frequency]
  
  cat("Found", length(valid_kmers), "k-mers with frequency between", min_frequency, "and", max_frequency, "\n")
  
  # Create binary matrix: proteins x k-mers
  protein_names <- names(protein_sequences)
  kmer_matrix <- matrix(0, nrow = length(protein_names), ncol = length(valid_kmers))
  rownames(kmer_matrix) <- protein_names
  colnames(kmer_matrix) <- valid_kmers
  
  # Fill the matrix
  for (i in seq_along(protein_names)) {
    protein_kmers <- all_kmers[all_kmers$protein == protein_names[i], "kmer"]
    kmer_matrix[i, protein_kmers] <- 1
  }
  
  # Find unique k-mers for each protein using greedy approach
  unique_kmers_list <- list()
  remaining_proteins <- protein_names
  
  cat("Finding minimal k-mer sets...\n")
  
  for (protein in protein_names) {
    if (length(remaining_proteins) == 0) break
    
    # Get k-mers for this protein
    protein_kmer_positions <- all_kmers[all_kmers$protein == protein, ]
    
    if (nrow(protein_kmer_positions) == 0) {
      cat("Warning: No k-mers found for protein", protein, "\n")
      next
    }
    
    # Find k-mers that are unique to this protein or have minimal overlap
    unique_kmers <- find_protein_unique_kmers(protein, protein_kmer_positions, kmer_matrix, 
                                            max_kmers_per_protein)
    
    if (length(unique_kmers) > 0) {
      unique_kmers_list[[protein]] <- unique_kmers
      cat("Protein", protein, ":", length(unique_kmers), "unique k-mers found\n")
    }
  }
  
  # Convert to data frame
  unique_kmers_df <- do.call(rbind, lapply(names(unique_kmers_list), function(protein) {
    kmers <- unique_kmers_list[[protein]]
    data.frame(
      protein = protein,
      kmer = names(kmers),
      position = unname(kmers),
      stringsAsFactors = FALSE
    )
  }))
  
  # Calculate coverage statistics
  coverage_stats <- calculate_kmer_coverage_stats(unique_kmers_df, protein_names)
  
  return(list(
    unique_kmers = unique_kmers_df,
    kmer_matrix = kmer_matrix,
    coverage_stats = coverage_stats
  ))
}

#' Find unique k-mers for a specific protein
#' @param protein_name Name of the protein
#' @param protein_kmers K-mers for this protein
#' @param kmer_matrix Binary matrix of all proteins x k-mers
#' @param max_kmers Maximum number of k-mers to return
#' @return Named vector of k-mer positions
find_protein_unique_kmers <- function(protein_name, protein_kmers, kmer_matrix, max_kmers) {
  
  # Get k-mers that appear in this protein
  protein_kmer_names <- protein_kmers$kmer
  protein_kmer_positions <- protein_kmers$position
  
  # Calculate discriminative power of each k-mer
  kmer_scores <- sapply(protein_kmer_names, function(kmer) {
    if (!(kmer %in% colnames(kmer_matrix))) return(0)
    # Score based on how many other proteins have this k-mer (fewer = better)
    other_proteins_with_kmer <- sum(kmer_matrix[rownames(kmer_matrix) != protein_name, kmer])
    # Higher score for k-mers that appear in fewer other proteins
    return(1 / (other_proteins_with_kmer + 1))
  })
  
  # Sort by discriminative power (highest first)
  sorted_indices <- order(kmer_scores, decreasing = TRUE)
  
  # Take top k-mers
  top_indices <- sorted_indices[1:min(length(sorted_indices), max_kmers)]
  
  # Return k-mer positions
  result <- protein_kmer_positions[top_indices]
  names(result) <- protein_kmer_names[top_indices]
  
  return(result)
}

#' Calculate k-mer coverage statistics
#' @param unique_kmers_df Data frame of unique k-mers
#' @param protein_names Vector of all protein names
#' @return List of coverage statistics
calculate_kmer_coverage_stats <- function(unique_kmers_df, protein_names) {
  
  if (nrow(unique_kmers_df) == 0) {
    return(list(
      total_proteins = length(protein_names),
      proteins_with_kmers = 0,
      total_unique_kmers = 0,
      avg_kmers_per_protein = 0,
      min_kmers_per_protein = 0,
      max_kmers_per_protein = 0
    ))
  }
  
  # Count k-mers per protein
  kmers_per_protein <- table(unique_kmers_df$protein)
  
  # Calculate statistics
  stats <- list(
    total_proteins = length(protein_names),
    proteins_with_kmers = length(kmers_per_protein),
    total_unique_kmers = nrow(unique_kmers_df),
    avg_kmers_per_protein = mean(kmers_per_protein),
    min_kmers_per_protein = min(kmers_per_protein),
    max_kmers_per_protein = max(kmers_per_protein)
  )
  
  return(stats)
}

#' Visualize unique k-mer coverage
#' @param unique_kmers_result Result from find_unique_protein_kmers
#' @param top_n Number of top proteins to show (default: 20)
#' @return ggplot object
plot_unique_kmer_coverage <- function(unique_kmers_result, top_n = 20) {
  
  kmers_df <- unique_kmers_result$unique_kmers
  stats <- unique_kmers_result$coverage_stats
  
  if (nrow(kmers_df) == 0) {
    cat("No unique k-mers to plot\n")
    return(NULL)
  }
  
  # Count k-mers per protein
  kmers_per_protein <- table(kmers_df$protein)
  kmers_per_protein_df <- data.frame(
    protein = names(kmers_per_protein),
    count = as.numeric(kmers_per_protein),
    stringsAsFactors = FALSE
  )
  
  # Sort and take top N
  kmers_per_protein_df <- kmers_per_protein_df[order(kmers_per_protein_df$count, decreasing = TRUE), ]
  if (nrow(kmers_per_protein_df) > top_n) {
    kmers_per_protein_df <- kmers_per_protein_df[1:top_n, ]
  }
  
  # Create plot
  p <- ggplot2::ggplot(kmers_per_protein_df, ggplot2::aes(x = reorder(protein, count), y = count)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = paste("Unique K-mers per Protein (Top", top_n, ")"),
      subtitle = paste("Total proteins with k-mers:", stats$proteins_with_kmers, "/", stats$total_proteins),
      x = "Protein",
      y = "Number of Unique K-mers"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 8),
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10)
    )
  
  return(p)
}

#' Export unique k-mers to files
#' @param unique_kmers_result Result from find_unique_protein_kmers
#' @param output_dir Directory to save files (default: "kmer_results")
#' @param prefix File prefix (default: "unique_kmers")
export_unique_kmers <- function(unique_kmers_result, output_dir = "kmer_results", prefix = "unique_kmers") {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Export unique k-mers
  kmers_file <- file.path(output_dir, paste0(prefix, "_kmers.tsv"))
  write.table(unique_kmers_result$unique_kmers, kmers_file, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Exported unique k-mers to:", kmers_file, "\n")
  
  # Export coverage statistics
  stats_file <- file.path(output_dir, paste0(prefix, "_stats.txt"))
  stats <- unique_kmers_result$coverage_stats
  writeLines(c(
    "Unique K-mer Coverage Statistics",
    "================================",
    paste("Total proteins:", stats$total_proteins),
    paste("Proteins with k-mers:", stats$proteins_with_kmers),
    paste("Total unique k-mers:", stats$total_unique_kmers),
    paste("Average k-mers per protein:", round(stats$avg_kmers_per_protein, 2)),
    paste("Min k-mers per protein:", stats$min_kmers_per_protein),
    paste("Max k-mers per protein:", stats$max_kmers_per_protein)
  ), stats_file)
  cat("Exported statistics to:", stats_file, "\n")
  
  # Export k-mer matrix
  matrix_file <- file.path(output_dir, paste0(prefix, "_matrix.tsv"))
  write.table(unique_kmers_result$kmer_matrix, matrix_file, sep = "\t", quote = FALSE)
  cat("Exported k-mer matrix to:", matrix_file, "\n")
} 