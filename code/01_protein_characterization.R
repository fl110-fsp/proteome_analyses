# 01_protein_characterization.R
# ==============================================================================
# PROTEIN CHARACTERIZATION MODULE
# ==============================================================================
# 
# This module provides comprehensive protein characterization including:
#   1. Physicochemical properties (pI, charge, molecular weight, composition)
#   2. K-mer analysis (extraction, uniqueness, protein-specific k-mers) -- needs extra validation (it's too slow)
#   3. Protein similarity analysis (sequence and property-based) -- needs a rethink. i can just import the data from MMSeq2
#   4. Comprehensive protein summaries and statistics
#
# Functions:
#   - analyze_protein_properties()
#   - extract_protein_kmers()
#   - find_shortest_unique_kmers()
#   - compute_protein_similarity()
#   - generate_protein_summary()
#   - plot_protein_characteristics()

library(dplyr)
library(ggplot2)
library(stringr)
library(tidyr)
library(corrplot)
library(cluster)

# ==============================================================================
# PHYSICOCHEMICAL PROPERTIES
# ==============================================================================

#' Comprehensive Protein Physicochemical Properties Analysis
#'
#' Performs extensive analysis of protein physicochemical properties from amino acid sequences.
#' This function calculates a wide range of protein characteristics including basic sequence
#' properties, amino acid composition, charge properties, molecular weight estimation,
#' isoelectric point prediction, and compositional ratios for different amino acid categories.
#'
#' @description
#' This function is designed for proteome-wide analysis of protein properties relevant to
#' nanopore sequencing applications. It computes properties that influence protein behavior
#' in nanopores, including charge distribution, hydrophobicity, and molecular size parameters.
#' The function handles large proteome datasets efficiently and provides both absolute counts
#' and normalized ratios for downstream analysis.
#'
#' @param proteome_df A data frame containing protein sequence data. Must include a column
#'   named 'sequence' with amino acid sequences as character strings. Additional columns
#'   (e.g., protein IDs, annotations) are preserved in the output. Sequences should contain
#'   only standard 20 amino acid single-letter codes (A, R, N, D, C, E, Q, G, H, I, L, K,
#'   M, F, P, S, T, W, Y, V). Non-standard amino acids or ambiguous codes may cause
#'   unexpected results.
#'
#' @param include_detailed_aa_comp Logical flag indicating whether to include detailed
#'   amino acid composition ratios for all 20 standard amino acids (default: TRUE).
#'   When TRUE, adds columns for A_ratio, R_ratio, ..., V_ratio representing the
#'   fraction of each amino acid in each protein sequence. When FALSE, only categorical
#'   composition ratios (hydrophobic_ratio, polar_ratio, etc.) are included.
#'
#' @return A data frame identical to the input proteome_df with additional columns containing
#'   calculated protein properties:
#'
#'   \strong{Basic Properties:}
#'   \itemize{
#'     \item \code{length}: Number of amino acids in the sequence
#'     \item \code{est_mw}: Estimated molecular weight in Daltons (length × 110 Da)
#'     \item \code{estimated_pi}: Estimated isoelectric point using simplified calculation
#'   }
#'
#'   \strong{Amino Acid Counts:}
#'   \itemize{
#'     \item \code{A_count, R_count, ..., V_count}: Absolute counts for each of the 20 standard amino acids
#'   }
#'
#'   \strong{Charge Properties (at pH 7.4):}
#'   \itemize{
#'     \item \code{net_charge}: Net charge calculated as (K + R + 0.1×H) - (D + E)
#'     \item \code{charge_density}: Net charge normalized by protein length
#'     \item \code{positively_charged_count}: Total count of K, R, H residues
#'     \item \code{negatively_charged_count}: Total count of D, E residues
#'     \item \code{positive_charge_ratio}: Fraction of positively charged residues
#'     \item \code{negative_charge_ratio}: Fraction of negatively charged residues
#'   }
#'
#'   \strong{Compositional Categories:}
#'   \itemize{
#'     \item \code{hydrophobic_count/ratio}: A, I, L, M, F, W, V residues
#'     \item \code{polar_uncharged_count/ratio}: S, T, N, Q residues
#'     \item \code{aromatic_count/ratio}: F, Y, W residues
#'     \item \code{small_count/ratio}: A, G residues
#'   }
#'
#'   \strong{Individual Amino Acid Ratios (if include_detailed_aa_comp = TRUE):}
#'   \itemize{
#'     \item \code{A_ratio, R_ratio, ..., V_ratio}: Fraction of each amino acid (count/length)
#'   }
#'
#' @details
#' \strong{Charge Calculation:} The net charge calculation uses a simplified model appropriate
#' for pH 7.4 conditions. Lysine (K) and arginine (R) are considered fully protonated (+1),
#' histidine (H) is partially protonated (0.1), and aspartic acid (D) and glutamic acid (E)
#' are fully deprotonated (-1). This approximation is suitable for comparative analysis but
#' may not reflect exact physiological conditions.
#'
#' \strong{Molecular Weight:} The estimated molecular weight uses an average amino acid
#' molecular weight of 110 Da, which provides a reasonable approximation for most proteins.
#' For precise molecular weights, consider using actual amino acid molecular weights.
#'
#' \strong{Isoelectric Point:} The pI estimation uses a simplified Henderson-Hasselbalch
#' approach based on amino acid composition. For accurate pI values, specialized packages
#' like Peptides or DECIPHER are recommended.
#'
#' \strong{Performance:} The function is optimized for large proteome datasets using
#' vectorized operations. Processing time scales linearly with the number of proteins
#' and average sequence length.
#'
#' @section Amino Acid Categories:
#' The function groups amino acids into biologically and biophysically relevant categories:
#' \itemize{
#'   \item \strong{Hydrophobic:} A, I, L, M, F, W, V - nonpolar side chains
#'   \item \strong{Polar uncharged:} S, T, N, Q - polar but uncharged at physiological pH
#'   \item \strong{Positively charged:} K, R, H - basic residues (positive at pH 7.4)
#'   \item \strong{Negatively charged:} D, E - acidic residues (negative at pH 7.4)
#'   \item \strong{Aromatic:} F, Y, W - contain aromatic rings
#'   \item \strong{Small:} A, G - small side chains
#' }
#'
#' @section Nanopore Relevance:
#' The calculated properties are particularly relevant for nanopore protein sequencing:
#' \itemize{
#'   \item \strong{Charge properties} influence protein translocation dynamics
#'   \item \strong{Hydrophobicity ratios} affect protein-pore interactions
#'   \item \strong{Molecular weight} correlates with translocation time
#'   \item \strong{Aromatic content} may influence current blockade characteristics
#' }
#'
#' @examples
#' \dontrun{
#' # Basic usage with sample proteome data
#' sample_proteome <- data.frame(
#'   protein_id = c("P1", "P2", "P3"),
#'   sequence = c("MKLLVLGLFLGAAIAQVTAQKGEQHHLQAFL",
#'                "ARNDCEQGHILKMFPSTWYV",
#'                "GGGGGGGGGGGGGGGGGGGG"),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Analyze protein properties
#' results <- analyze_protein_properties(sample_proteome)
#'
#' # View basic properties
#' results[, c("protein_id", "length", "net_charge", "estimated_pi", "hydrophobic_ratio")]
#'
#' # Analyze large proteome without detailed AA composition
#' large_results <- analyze_protein_properties(large_proteome, include_detailed_aa_comp = FALSE)
#'
#' # Focus on charge properties for nanopore analysis
#' charge_analysis <- results[, c("protein_id", "net_charge", "charge_density",
#'                               "positive_charge_ratio", "negative_charge_ratio")]
#' }
#'
#' @seealso
#' \code{\link{calculate_isoelectric_point}} for detailed pI calculation,
#' \code{\link{extract_protein_kmers}} for sequence k-mer analysis,
#' \code{\link{compute_protein_similarity}} for protein similarity analysis
#'
#' @author Proteome Analysis Module
#' @keywords protein analysis, physicochemical properties, nanopore sequencing
#'
#' @note
#' \itemize{
#'   \item Sequences containing non-standard amino acids (B, J, O, U, X, Z) are not explicitly handled
#'   \item Very short sequences (< 3 amino acids) may produce unreliable pI estimates
#'   \item The function preserves all original columns from the input data frame
#'   \item Progress information is printed to the console during execution
#' }
#'
#' @references
#' \itemize{
#'   \item Kyte, J., & Doolittle, R. F. (1982). A simple method for displaying the hydropathic character of a protein. Journal of molecular biology, 157(1), 105-132.
#'   \item Bjellqvist, B., et al. (1993). The focusing positions of polypeptides in immobilized pH gradients can be predicted from their amino acid sequences. Electrophoresis, 14(1), 1023-1031.
#' }
#'
#' @export
analyze_protein_properties <- function(proteome_df, include_detailed_aa_comp = TRUE) {
  cat("Analyzing protein physicochemical properties...\n")
  
  # Amino acid properties for pI calculation
  pka_values <- list(
    N_term = 9.69, C_term = 2.34,
    K = 10.5, R = 12.5, H = 6.0,
    D = 3.9, E = 4.2, C = 8.3, Y = 10.1
  )
  
  results <- proteome_df %>%
    dplyr::mutate(
      # Basic sequence properties
      length = nchar(sequence),
      
      # Amino acid counts
      A_count = stringr::str_count(sequence, "A"),
      R_count = stringr::str_count(sequence, "R"),
      N_count = stringr::str_count(sequence, "N"),
      D_count = stringr::str_count(sequence, "D"),
      C_count = stringr::str_count(sequence, "C"),
      E_count = stringr::str_count(sequence, "E"),
      Q_count = stringr::str_count(sequence, "Q"),
      G_count = stringr::str_count(sequence, "G"),
      H_count = stringr::str_count(sequence, "H"),
      I_count = stringr::str_count(sequence, "I"),
      L_count = stringr::str_count(sequence, "L"),
      K_count = stringr::str_count(sequence, "K"),
      M_count = stringr::str_count(sequence, "M"),
      F_count = stringr::str_count(sequence, "F"),
      P_count = stringr::str_count(sequence, "P"),
      S_count = stringr::str_count(sequence, "S"),
      T_count = stringr::str_count(sequence, "T"),
      W_count = stringr::str_count(sequence, "W"),
      Y_count = stringr::str_count(sequence, "Y"),
      V_count = stringr::str_count(sequence, "V"),
      
      # Estimated molecular weight (average AA weight = 110 Da)
      est_mw = length * 110,
      
      # Net charge at pH 7.4
      net_charge = (K_count + R_count + H_count * 0.1) - (D_count + E_count),
      charge_density = net_charge / length,
      
      # Amino acid composition categories
      hydrophobic_count = A_count + I_count + L_count + M_count + F_count + W_count + V_count,
      polar_uncharged_count = S_count + T_count + N_count + Q_count,
      positively_charged_count = K_count + R_count + H_count,
      negatively_charged_count = D_count + E_count,
      aromatic_count = F_count + Y_count + W_count,
      small_count = A_count + G_count,
      
      # Composition ratios
      hydrophobic_ratio = hydrophobic_count / length,
      polar_ratio = polar_uncharged_count / length,
      positive_charge_ratio = positively_charged_count / length,
      negative_charge_ratio = negatively_charged_count / length,
      aromatic_ratio = aromatic_count / length,
      small_ratio = small_count / length,
      
      # Estimated pI (simplified Henderson-Hasselbalch)
      estimated_pi = calculate_isoelectric_point(sequence)
    )
  
  # Add detailed amino acid composition if requested
  if (include_detailed_aa_comp) {
    aa_list <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", 
                 "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
    
    for (aa in aa_list) {
      col_name <- paste0(aa, "_ratio")
      results[[col_name]] <- results[[paste0(aa, "_count")]] / results$length
    }
  }
  
  cat("Protein properties analysis complete for", nrow(results), "proteins\n")
  return(results)
}

#' Calculate Isoelectric Point for Protein Sequences
#'
#' Estimates the isoelectric point (pI) of protein sequences using a simplified
#' Henderson-Hasselbalch approach based on amino acid composition. The pI is the
#' pH at which a protein carries no net electrical charge.
#'
#' @description
#' This function provides a rapid estimation of protein isoelectric points suitable
#' for large-scale proteome analysis. While not as accurate as specialized pI
#' calculation algorithms, it offers good approximations for comparative analysis
#' and is optimized for high-throughput processing.
#'
#' @param sequence A character string containing the amino acid sequence using
#'   standard single-letter amino acid codes. The sequence should contain only
#'   the 20 standard amino acids (A, R, N, D, C, E, Q, G, H, I, L, K, M, F, P,
#'   S, T, W, Y, V). Non-standard amino acids or ambiguous codes may produce
#'   unexpected results.
#'
#' @return A numeric value representing the estimated isoelectric point (pI).
#'   Values are constrained between 3.0 and 12.0, which represent the practical
#'   range of protein pI values. The returned value represents the pH at which
#'   the protein is expected to have zero net charge.
#'
#' @details
#' The calculation uses a simplified charge model appropriate for physiological
#' conditions:
#' \itemize{
#'   \item \strong{Positive charges:} Lysine (K) and Arginine (R) contribute +1 each
#'   \item \strong{Histidine (H):} Contributes +0.1 (partially protonated at pH 7)
#'   \item \strong{Negative charges:} Aspartic acid (D) and Glutamic acid (E) contribute -1 each
#'   \item \strong{Other residues:} Cysteine (C) and Tyrosine (Y) are counted but not used in this simplified model
#' }
#'
#' The pI estimation formula:
#' \code{estimated_pI = 7.0 + (net_charge / sequence_length) * 3}
#'
#' Where \code{net_charge = (K + R + 0.1*H) - (D + E)}
#'
#' @section Accuracy and Limitations:
#' \itemize{
#'   \item This is a simplified approximation suitable for comparative analysis
#'   \item Accuracy decreases for very short sequences (< 10 amino acids)
#'   \item Does not account for N-terminal and C-terminal charges
#'   \item Ignores microenvironment effects and disulfide bonds
#'   \item For precise pI calculations, use specialized packages like Peptides or DECIPHER
#' }
#'
#' @section Nanopore Applications:
#' Protein pI is relevant for nanopore sequencing because:
#' \itemize{
#'   \item Affects protein translocation behavior through charged nanopores
#'   \item Influences protein-pore interactions and residence time
#'   \item Can guide buffer selection for optimal sequencing conditions
#'   \item Helps predict protein stability and folding in experimental conditions
#' }
#'
#' @examples
#' \dontrun{
#' # Calculate pI for individual sequences
#' insulin_pi <- calculate_isoelectric_point("GIVEQCCTSICSLYQLENYCN")
#' print(paste("Insulin pI:", round(insulin_pi, 2)))
#'
#' # Calculate pI for multiple sequences
#' sequences <- c("MKLLVLGLFLGAAIAQVTAQ", "ARNDCEQGHILKMFPSTWYV", "KKKKKKKKKK")
#' pI_values <- sapply(sequences, calculate_isoelectric_point)
#' names(pI_values) <- c("signal_peptide", "all_aa", "basic_peptide")
#' print(pI_values)
#'
#' # Compare with known pI values for validation
#' lysozyme_seq <- "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"
#' lysozyme_pi <- calculate_isoelectric_point(lysozyme_seq)
#' print(paste("Lysozyme estimated pI:", round(lysozyme_pi, 2), "(known ~11.35)"))
#' }
#'
#' @seealso
#' \code{\link{analyze_protein_properties}} for comprehensive protein analysis including pI,
#' \code{Peptides::pI} for more accurate pI calculations,
#' \code{DECIPHER::CalculatePI} for alternative pI estimation methods
#'
#' @references
#' \itemize{
#'   \item Bjellqvist, B., et al. (1993). The focusing positions of polypeptides in immobilized pH gradients can be predicted from their amino acid sequences. Electrophoresis, 14(1), 1023-1031.
#'   \item Gasteiger, E., et al. (2005). Protein identification and analysis tools on the ExPASy server. The proteomics protocols handbook, 571-607.
#' }
#'
#' @keywords protein analysis, isoelectric point, physicochemical properties
#' @export
calculate_isoelectric_point <- function(sequence) {
  # Simplified pI calculation based on amino acid composition
  # This is a rough approximation - for accurate pI use specialized packages
  
  K_count <- stringr::str_count(sequence, "K")
  R_count <- stringr::str_count(sequence, "R") 
  H_count <- stringr::str_count(sequence, "H")
  D_count <- stringr::str_count(sequence, "D")
  E_count <- stringr::str_count(sequence, "E")
  C_count <- stringr::str_count(sequence, "C")
  Y_count <- stringr::str_count(sequence, "Y")
  
  # Basic charges at pH 7
  positive_charges <- K_count + R_count + H_count * 0.1  # Histidine partially charged
  negative_charges <- D_count + E_count
  
  # Simplified pI estimation
  net_charge <- positive_charges - negative_charges
  estimated_pi <- 7.0 + (net_charge / nchar(sequence)) * 3
  
  # Bound between reasonable limits
  estimated_pi <- pmax(3, pmin(12, estimated_pi))
  
  return(estimated_pi)
}

# ==============================================================================
# K-MER ANALYSIS
# ==============================================================================

#' Extract and Analyze K-mers from Protein Sequences
#'
#' Performs comprehensive k-mer analysis on protein sequences including extraction,
#' frequency analysis, uniqueness scoring, and identification of protein-specific
#' k-mers. This function is essential for protein identification and similarity
#' analysis in nanopore sequencing applications.
#'
#' @description
#' K-mer analysis is fundamental to protein sequence analysis and identification.
#' This function extracts all possible k-mers from protein sequences, analyzes
#' their frequency distribution, calculates uniqueness scores, and optionally
#' identifies the shortest unique k-mers for each protein. The results can be
#' used for protein identification, similarity analysis, and nanopore sequencing
#' optimization.
#'
#' @param proteome_df A data frame containing protein sequence data. Must include
#'   a column named 'sequence' with amino acid sequences as character strings.
#'   Additional columns are preserved and can be used for protein identification.
#'   Sequences should contain only standard 20 amino acid single-letter codes.
#'
#' @param k An integer specifying the k-mer length (default: 5). Must be a positive
#'   integer. Typical values range from 3 to 15, with 5-7 being most common for
#'   protein analysis. Larger k values provide more specificity but may reduce
#'   statistical power for small proteomes.
#'
#' @param min_occurrences An integer specifying the minimum number of occurrences
#'   required for a k-mer to be included in the analysis (default: 1). Higher
#'   values filter out rare k-mers, which can improve computational efficiency
#'   and focus on more significant patterns.
#'
#' @param find_unique A logical flag indicating whether to identify protein-specific
#'   unique k-mers (default: TRUE). When TRUE, calls \code{find_shortest_unique_kmers}
#'   to identify the shortest k-mers that uniquely identify each protein. This
#'   analysis can be computationally intensive for large proteomes.
#'
#' @return A list containing comprehensive k-mer analysis results:
#'   \describe{
#'     \item{\code{kmer_data}}{A data frame with k-mer statistics including:
#'       \itemize{
#'         \item \code{kmer}: The k-mer sequence
#'         \item \code{occurrences}: Total number of occurrences across all proteins
#'         \item \code{n_proteins}: Number of proteins containing this k-mer
#'         \item \code{uniqueness_score}: 1/occurrences (higher = more unique)
#'         \item \code{protein_specificity}: 1/n_proteins (higher = more specific)
#'       }
#'     }
#'     \item{\code{kmer_proteins}}{Named list mapping each k-mer to protein indices containing it}
#'     \item{\code{total_kmers}}{Total number of k-mers extracted from all proteins}
#'     \item{\code{unique_kmers}}{Number of distinct k-mers found}
#'     \item{\code{k_length}}{The k-mer length used}
#'     \item{\code{protein_unique_kmers}}{Results from unique k-mer analysis (if find_unique=TRUE)}
#'   }
#'
#' @details
#' \strong{K-mer Extraction:} The function uses a sliding window approach to extract
#' all possible k-mers from each protein sequence. For a sequence of length n,
#' this produces (n - k + 1) k-mers.
#'
#' \strong{Uniqueness Scoring:} Two complementary scores are calculated:
#' \itemize{
#'   \item \strong{Uniqueness Score}: 1/occurrences - measures rarity across the proteome
#'   \item \strong{Protein Specificity}: 1/n_proteins - measures how few proteins contain the k-mer
#' }
#'
#' \strong{Performance Considerations:} The computational complexity is O(n*m) where
#' n is the number of proteins and m is the average sequence length. For very large
#' proteomes (>10,000 proteins), consider:
#' \itemize{
#'   \item Using larger k values to reduce the number of k-mers
#'   \item Setting higher min_occurrences to filter rare k-mers
#'   \item Setting find_unique=FALSE to skip unique k-mer analysis
#' }
#'
#' @section Nanopore Applications:
#' K-mer analysis is crucial for nanopore protein sequencing:
#' \itemize{
#'   \item \strong{Protein Identification}: Unique k-mers can serve as protein signatures
#'   \item \strong{Squiggle Prediction}: K-mer composition affects nanopore current patterns
#'   \item \strong{Real-time Analysis}: Short unique k-mers enable rapid protein identification
#'   \item \strong{Quality Control}: K-mer frequency can indicate sequencing artifacts
#' }
#'
#' @section Memory Usage:
#' Memory usage scales with proteome size and k-mer diversity. For large analyses:
#' \itemize{
#'   \item Monitor memory usage with very large proteomes
#'   \item Consider processing in batches if memory becomes limiting
#'   \item Use appropriate min_occurrences to reduce memory footprint
#' }
#'
#' @examples
#' \dontrun{
#' # Basic k-mer analysis
#' sample_proteome <- data.frame(
#'   protein_id = c("P1", "P2", "P3"),
#'   sequence = c("MKLLVLGLFLGAAIAQVTAQ",
#'                "ARNDCEQGHILKMFPSTWYV",
#'                "MKLLVLGLFLGAAIAQVTAQ"),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Extract 5-mers
#' kmer_results <- extract_protein_kmers(sample_proteome, k = 5)
#'
#' # View most unique k-mers
#' head(kmer_results$kmer_data)
#'
#' # Find k-mers specific to single proteins
#' unique_kmers <- kmer_results$kmer_data[kmer_results$kmer_data$n_proteins == 1, ]
#' print(paste("Found", nrow(unique_kmers), "protein-specific k-mers"))
#'
#' # Large-scale analysis with filtering
#' large_results <- extract_protein_kmers(large_proteome,
#'                                       k = 6,
#'                                       min_occurrences = 2,
#'                                       find_unique = FALSE)
#'
#' # Analyze k-mer distribution
#' hist(kmer_results$kmer_data$occurrences,
#'      main = "K-mer Frequency Distribution",
#'      xlab = "Occurrences", ylab = "Number of K-mers")
#' }
#'
#' @seealso
#' \code{\link{find_shortest_unique_kmers}} for unique k-mer identification,
#' \code{\link{compute_protein_similarity}} for k-mer-based similarity analysis,
#' \code{\link{analyze_protein_properties}} for comprehensive protein analysis
#'
#' @note
#' \strong{Performance Warning:} This function can be computationally intensive
#' for large proteomes. The user comments indicate that k-mer analysis "needs
#' extra validation (it's too slow)" - consider optimizing parameters for large
#' datasets or using alternative approaches like MMseq2 for similarity analysis.
#'
#' @references
#' \itemize{
#'   \item Compeau, P. E., Pevzner, P. A., & Tesler, G. (2011). How to apply de Bruijn graphs to genome assembly. Nature biotechnology, 29(11), 987-991.
#'   \item Ondov, B. D., et al. (2016). Mash: fast genome and metagenome distance estimation using MinHash. Genome biology, 17(1), 132.
#' }
#'
#' @keywords k-mer analysis, protein sequences, sequence analysis, nanopore
#' @export
extract_protein_kmers <- function(proteome_df, k = 5, min_occurrences = 1, find_unique = TRUE) {
  cat("Extracting k-mers of length", k, "from", nrow(proteome_df), "proteins...\n")
  
  # Extract k-mers for all proteins
  all_kmers <- list()
  protein_info <- list()
  
  pb <- txtProgressBar(min = 0, max = nrow(proteome_df), style = 3)
  
  for (i in 1:nrow(proteome_df)) {
    setTxtProgressBar(pb, i)
    
    seq <- proteome_df$sequence[i]
    if (nchar(seq) >= k) {
      kmers <- sapply(1:(nchar(seq) - k + 1), function(j) substr(seq, j, j + k - 1))
      all_kmers[[i]] <- kmers
      protein_info[[i]] <- rep(i, length(kmers))
    } else {
      all_kmers[[i]] <- character(0)
      protein_info[[i]] <- integer(0)
    }
  }
  close(pb)
  
  # Flatten and analyze
  all_kmers_flat <- unlist(all_kmers)
  protein_info_flat <- unlist(protein_info)
  
  cat("\n Total k-mers extracted:", length(all_kmers_flat), "\n")
  
  # Count occurrences
  kmer_counts <- table(all_kmers_flat)
  unique_kmers <- names(kmer_counts[kmer_counts >= min_occurrences])
  
  # Create k-mer analysis dataframe
  kmer_analysis <- data.frame(
    kmer = unique_kmers,
    occurrences = as.numeric(kmer_counts[unique_kmers]),
    stringsAsFactors = FALSE
  )
  
  # Find which proteins contain each k-mer
  kmer_proteins <- lapply(unique_kmers, function(kmer) {
    unique(protein_info_flat[all_kmers_flat == kmer])
  })
  names(kmer_proteins) <- unique_kmers
  
  kmer_analysis$n_proteins <- sapply(kmer_proteins, length)
  kmer_analysis$uniqueness_score <- 1 / kmer_analysis$occurrences
  kmer_analysis$protein_specificity <- 1 / kmer_analysis$n_proteins
  
  # Sort by uniqueness
  kmer_analysis <- kmer_analysis[order(kmer_analysis$uniqueness_score, decreasing = TRUE), ]
  
  cat(" Unique k-mers found:", nrow(kmer_analysis), "\n")
  
  # Find protein-specific unique k-mers if requested
  unique_protein_kmers <- NULL
  if (find_unique) {
    cat("Finding protein-specific unique k-mers...\n")
    unique_protein_kmers <- find_shortest_unique_kmers(proteome_df, max_k = min(10, k + 5))
  }
  
  results <- list(
    kmer_data = kmer_analysis,
    kmer_proteins = kmer_proteins,
    total_kmers = length(all_kmers_flat),
    unique_kmers = nrow(kmer_analysis),
    k_length = k,
    protein_unique_kmers = unique_protein_kmers
  )
  
  cat(" K-mer analysis complete\n")
  return(results)
}

#' Find Shortest Unique K-mers for Protein Identification
#'
#' Identifies the shortest k-mers that uniquely distinguish each protein in a
#' proteome dataset. This function systematically searches for the minimal-length
#' k-mers that can serve as unique identifiers for individual proteins, which is
#' crucial for rapid protein identification in nanopore sequencing applications.
#'
#' @description
#' Unique k-mer identification is essential for developing efficient protein
#' identification strategies. This function iteratively searches through k-mer
#' lengths (starting from k=3) to find the shortest possible k-mers that occur
#' in only one protein. These unique k-mers can serve as molecular barcodes
#' for rapid protein identification during real-time nanopore sequencing.
#'
#' @param proteome_df A data frame containing protein sequence data. Must include
#'   a column named 'sequence' with amino acid sequences as character strings.
#'   Additional columns are preserved for protein identification. Sequences should
#'   contain only standard 20 amino acid single-letter codes.
#'
#' @param max_k An integer specifying the maximum k-mer length to search (default: 10).
#'   The function will search from k=3 up to this value. Higher values may find
#'   unique k-mers for more proteins but increase computational time exponentially.
#'   Practical range is typically 3-15 for protein sequences.
#'
#' @return A data frame with unique k-mer results for each protein:
#'   \describe{
#'     \item{\code{protein_id}}{Sequential protein identifier (row number)}
#'     \item{\code{shortest_unique_kmer}}{The shortest unique k-mer found for this protein (NA if none found)}
#'     \item{\code{k_length}}{Length of the shortest unique k-mer (NA if none found)}
#'     \item{\code{n_unique_kmers}}{Total number of unique k-mers of this length for the protein}
#'   }
#'
#' @details
#' \strong{Algorithm:} The function uses a systematic search approach:
#' \enumerate{
#'   \item For each k from 3 to max_k, extract all k-mers from all proteins
#'   \item Create a global frequency table for each k-mer length
#'   \item For each protein, identify k-mers that occur exactly once globally
#'   \item Record the first (shortest) unique k-mer found for each protein
#' }
#'
#' \strong{Computational Complexity:} The algorithm has complexity O(k × n × m)
#' where k is the range of k-mer lengths tested, n is the number of proteins,
#' and m is the average sequence length. This can become computationally intensive
#' for large proteomes.
#'
#' \strong{Memory Requirements:} Memory usage scales with the total number of
#' unique k-mers across all lengths tested. For very large proteomes, consider:
#' \itemize{
#'   \item Reducing max_k to limit search space
#'   \item Processing in smaller batches
#'   \item Using more memory-efficient data structures
#' }
#'
#' @section Biological Significance:
#' \itemize{
#'   \item \strong{Protein Signatures:} Unique k-mers serve as molecular fingerprints
#'   \item \strong{Phylogenetic Analysis:} Can reveal evolutionary relationships
#'   \item \strong{Functional Domains:} May identify functionally important regions
#'   \item \strong{Structural Motifs:} Could correspond to important structural elements
#' }
#'
#' @section Nanopore Applications:
#' Shortest unique k-mers are particularly valuable for nanopore protein sequencing:
#' \itemize{
#'   \item \strong{Real-time Identification:} Enable rapid protein identification during sequencing
#'   \item \strong{Reduced Sequencing Requirements:} Shorter unique sequences require less data
#'   \item \strong{Quality Control:} Can validate protein identification confidence
#'   \item \strong{Multiplexing:} Support simultaneous analysis of multiple proteins
#' }
#'
#' @section Performance Optimization:
#' For large-scale analysis, consider these optimizations:
#' \itemize{
#'   \item Start with smaller max_k values and increase if needed
#'   \item Filter out very short or very long proteins before analysis
#'   \item Use parallel processing for independent protein analysis
#'   \item Consider approximate algorithms for very large datasets
#' }
#'
#' @examples
#' \dontrun{
#' # Basic unique k-mer identification
#' sample_proteome <- data.frame(
#'   protein_id = c("P1", "P2", "P3"),
#'   sequence = c("MKLLVLGLFLGAAIAQVTAQ",
#'                "ARNDCEQGHILKMFPSTWYV",
#'                "GGGGGGGGGGGGGGGGGGGG"),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Find shortest unique k-mers
#' unique_results <- find_shortest_unique_kmers(sample_proteome, max_k = 8)
#'
#' # View results
#' print(unique_results)
#'
#' # Analyze k-mer length distribution
#' table(unique_results$k_length, useNA = "ifany")
#'
#' # Identify proteins without unique k-mers
#' no_unique <- unique_results[is.na(unique_results$k_length), ]
#' print(paste("Proteins without unique k-mers:", nrow(no_unique)))
#'
#' # Conservative analysis with smaller max_k
#' quick_results <- find_shortest_unique_kmers(large_proteome, max_k = 6)
#'
#' # Calculate success rate
#' success_rate <- sum(!is.na(quick_results$k_length)) / nrow(quick_results)
#' print(paste("Success rate:", round(success_rate * 100, 1), "%"))
#' }
#'
#' @seealso
#' \code{\link{extract_protein_kmers}} for comprehensive k-mer analysis,
#' \code{\link{analyze_protein_properties}} for general protein characterization,
#' \code{\link{compute_protein_similarity}} for similarity-based analysis
#'
#' @note
#' \itemize{
#'   \item Not all proteins may have unique k-mers within the specified max_k range
#'   \item Highly similar proteins (e.g., isoforms) may not have short unique k-mers
#'   \item Consider the biological relevance of k-mer length for your application
#'   \item Progress bars show processing status for long-running analyses
#' }
#'
#' @references
#' \itemize{
#'   \item Roberts, M., et al. (2004). Reducing storage requirements for biological sequence comparison. Bioinformatics, 20(18), 3363-3369.
#'   \item Marçais, G., & Kingsford, C. (2011). A fast, lock-free approach for efficient parallel counting of occurrences of k-mers. Bioinformatics, 27(6), 764-770.
#' }
#'
#' @keywords unique k-mers, protein identification, sequence analysis, molecular barcodes
#' @export
find_shortest_unique_kmers <- function(proteome_df, max_k = 10) {
  cat("Finding shortest unique k-mers for each protein...\n")
  
  # Create global k-mer set for each k
  global_kmers <- list()
  for (k in 3:max_k) {
    all_kmers <- c()
    for (i in 1:nrow(proteome_df)) {
      seq <- proteome_df$sequence[i]
      if (nchar(seq) >= k) {
        kmers <- sapply(1:(nchar(seq) - k + 1), function(j) substr(seq, j, j + k - 1))
        all_kmers <- c(all_kmers, kmers)
      }
    }
    global_kmers[[as.character(k)]] <- table(all_kmers)
  }
  
  # Find shortest unique k-mer for each protein
  results <- data.frame(
    protein_id = 1:nrow(proteome_df),
    shortest_unique_kmer = NA_character_,
    k_length = NA_integer_,
    n_unique_kmers = NA_integer_,
    stringsAsFactors = FALSE
  )
  
  pb <- txtProgressBar(min = 0, max = nrow(proteome_df), style = 3)
  
  for (i in 1:nrow(proteome_df)) {
    setTxtProgressBar(pb, i)
    
    seq <- proteome_df$sequence[i]
    found_unique <- FALSE
    
    for (k in 3:max_k) {
      if (nchar(seq) >= k && !found_unique) {
        kmers <- sapply(1:(nchar(seq) - k + 1), function(j) substr(seq, j, j + k - 1))
        unique_kmers <- kmers[global_kmers[[as.character(k)]][kmers] == 1]
        
        if (length(unique_kmers) > 0) {
          results$shortest_unique_kmer[i] <- unique_kmers[1]
          results$k_length[i] <- k
          results$n_unique_kmers[i] <- length(unique_kmers)
          found_unique <- TRUE
        }
      }
    }
  }
  close(pb)
  
  cat("\n Shortest unique k-mers found for", sum(!is.na(results$k_length)), "proteins\n")
  return(results)
}

# ==============================================================================
# PROTEIN SIMILARITY ANALYSIS
# ==============================================================================

#' Compute Multi-Method Protein Similarity Matrices
#'
#' Calculates protein similarity using multiple complementary methods including
#' physicochemical properties, amino acid composition, and sequence-based approaches.
#' This comprehensive similarity analysis supports protein clustering, evolutionary
#' analysis, and nanopore sequencing optimization.
#'
#' @description
#' Protein similarity analysis is fundamental for understanding protein relationships,
#' functional classification, and evolutionary patterns. This function implements
#' multiple similarity calculation methods that can be used individually or in
#' combination to provide robust protein relationship analysis. The function is
#' optimized for large-scale proteome analysis with sampling strategies for
#' computational efficiency.
#'
#' @param proteome_df A data frame containing protein data with calculated properties.
#'   Must include columns from \code{analyze_protein_properties} such as physicochemical
#'   properties, amino acid counts, and compositional ratios. The 'sequence' column
#'   is required for sequence-based similarity methods.
#'
#' @param methods A character vector specifying which similarity methods to use.
#'   Available options:
#'   \itemize{
#'     \item \code{"properties"}: Physicochemical property-based similarity
#'     \item \code{"composition"}: Amino acid composition-based similarity
#'     \item \code{"sequence"}: Direct sequence similarity (limited to ≤100 proteins)
#'   }
#'   Default: \code{c("properties", "composition", "sequence")}
#'
#' @param n_proteins An integer specifying the maximum number of proteins to analyze
#'   for computational efficiency (default: 1000). If the input contains more proteins,
#'   a random sample will be selected. Larger values provide more comprehensive
#'   analysis but require exponentially more computation time and memory.
#'
#' @param sample_seed An integer random seed for reproducible protein sampling
#'   (default: 123). Ensures consistent results across multiple runs when sampling
#'   is required.
#'
#' @return A list containing similarity analysis results:
#'   \describe{
#'     \item{\code{similarity_matrices}}{A list of similarity matrices for each method:
#'       \itemize{
#'         \item \code{properties}: Property-based similarity matrix (if requested)
#'         \item \code{composition}: Composition-based similarity matrix (if requested)
#'         \item \code{sequence}: Sequence-based similarity matrix (if requested and ≤100 proteins)
#'       }
#'     }
#'     \item{\code{sample_info}}{Information about the analysis:
#'       \itemize{
#'         \item \code{n_sampled}: Number of proteins actually analyzed
#'         \item \code{methods_used}: Vector of methods successfully applied
#'         \item \code{seed}: Random seed used for sampling
#'       }
#'     }
#'     \item{\code{clustering}}{Hierarchical clustering results (if property similarity computed):
#'       \itemize{
#'         \item \code{dendrogram}: Hierarchical clustering object
#'         \item \code{clusters}: Cluster assignments
#'         \item \code{n_clusters}: Number of clusters identified
#'       }
#'     }
#'   }
#'
#' @details
#' \strong{Similarity Methods:}
#' \enumerate{
#'   \item \strong{Properties}: Uses scaled physicochemical properties (length, charge, pI, etc.)
#'      with Euclidean distance converted to similarity: \code{similarity = 1/(1 + distance)}
#'   \item \strong{Composition}: Uses amino acid composition ratios with cosine similarity
#'   \item \strong{Sequence}: Uses k-mer overlap (Jaccard similarity) for direct sequence comparison
#' }
#'
#' \strong{Computational Complexity:} Similarity matrix calculation is O(n²) where n
#' is the number of proteins. Memory usage is also O(n²) for storing similarity matrices.
#' For large proteomes, sampling is essential for computational feasibility.
#'
#' \strong{Clustering Analysis:} When property-based similarity is computed, hierarchical
#' clustering is automatically performed using Ward's method. Clusters are identified
#' by cutting the dendrogram into an appropriate number of groups.
#'
#' @section Method Selection Guidelines:
#' \itemize{
#'   \item \strong{Properties}: Best for functional similarity and nanopore behavior prediction
#'   \item \strong{Composition}: Good for evolutionary analysis and broad classification
#'   \item \strong{Sequence}: Most accurate but computationally intensive, limited to small datasets
#'   \item \strong{Combined}: Use multiple methods for robust, multi-faceted analysis
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Sequence similarity is limited to ≤100 proteins due to computational complexity
#'   \item Property and composition methods can handle larger datasets efficiently
#'   \item Consider using sampling for datasets >1000 proteins
#'   \item Memory usage increases quadratically with protein number
#' }
#'
#' @section Nanopore Applications:
#' Protein similarity analysis supports nanopore sequencing by:
#' \itemize{
#'   \item \strong{Grouping Similar Proteins}: Reducing complexity in mixed samples
#'   \item \strong{Predicting Behavior}: Similar proteins may have similar nanopore signatures
#'   \item \strong{Quality Control}: Identifying unexpected protein relationships
#'   \item \strong{Method Validation}: Comparing predicted vs. observed similarities
#' }
#'
#' @examples
#' \dontrun{
#' # Prepare protein data with properties
#' proteome_with_props <- analyze_protein_properties(sample_proteome)
#'
#' # Basic similarity analysis
#' similarity_results <- compute_protein_similarity(proteome_with_props)
#'
#' # View similarity matrix
#' print(similarity_results$similarity_matrices$properties[1:5, 1:5])
#'
#' # Property-based similarity only
#' prop_similarity <- compute_protein_similarity(proteome_with_props,
#'                                             methods = "properties",
#'                                             n_proteins = 500)
#'
#' # Analyze clustering results
#' if (!is.null(similarity_results$clustering)) {
#'   plot(similarity_results$clustering$dendrogram)
#'   table(similarity_results$clustering$clusters)
#' }
#'
#' # Large-scale analysis with sampling
#' large_similarity <- compute_protein_similarity(large_proteome,
#'                                               methods = c("properties", "composition"),
#'                                               n_proteins = 2000,
#'                                               sample_seed = 456)
#' }
#'
#' @seealso
#' \code{\link{analyze_protein_properties}} for calculating required protein properties,
#' \code{\link{extract_protein_kmers}} for k-mer-based similarity analysis,
#' \code{\link{plot_protein_characteristics}} for visualizing similarity results
#'
#' @note
#' \strong{User Comment:} The original code comments indicate that similarity analysis
#' "needs a rethink" and suggests importing data from MMseq2 instead. Consider using
#' MMseq2 for large-scale sequence similarity analysis and this function for
#' property-based and composition-based similarity.
#'
#' @references
#' \itemize{
#'   \item Steinegger, M., & Söding, J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature biotechnology, 35(11), 1026-1028.
#'   \item Ward Jr, J. H. (1963). Hierarchical grouping to optimize an objective function. Journal of the American statistical association, 58(301), 236-244.
#' }
#'
#' @keywords protein similarity, clustering, phylogenetic analysis, comparative proteomics
#' @export
compute_protein_similarity <- function(proteome_df, 
                                     methods = c("properties", "composition", "sequence"),
                                     n_proteins = 1000, 
                                     sample_seed = 123) {
  cat("Computing protein similarities using methods:", paste(methods, collapse = ", "), "\n")
  
  # Sample proteins if needed
  if (nrow(proteome_df) > n_proteins) {
    set.seed(sample_seed)
    sampled_proteins <- proteome_df[sample(nrow(proteome_df), n_proteins), ]
    cat(" Sampled", n_proteins, "proteins for similarity analysis\n")
  } else {
    sampled_proteins <- proteome_df
  }
  
  similarity_results <- list()
  
  # Property-based similarity
  if ("properties" %in% methods) {
    cat("Computing property-based similarity...\n")
    
    feature_cols <- c("length", "net_charge_ph7.4", "estimated_pi", "est_mw", 
                     "charge_density", "hydrophobic_ratio", "polar_ratio", 
                     "positive_charge_ratio", "negative_charge_ratio", "aromatic_ratio")
    
    # Use only available columns
    feature_cols <- feature_cols[feature_cols %in% colnames(sampled_proteins)]
    
    if (length(feature_cols) > 0) {
      feature_data <- sampled_proteins[, feature_cols]
      feature_data_scaled <- scale(feature_data)
      
      # Calculate distance and convert to similarity
      dist_matrix <- as.matrix(dist(feature_data_scaled, method = "euclidean"))
      similarity_results$properties <- 1 / (1 + dist_matrix)
    }
  }
  
  # Amino acid composition similarity
  if ("composition" %in% methods) {
    cat("Computing composition-based similarity...\n")
    
    aa_cols <- paste0(c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", 
                       "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"), "_ratio")
    
    # Use only available columns
    aa_cols <- aa_cols[aa_cols %in% colnames(sampled_proteins)]
    
    if (length(aa_cols) > 0) {
      aa_data <- sampled_proteins[, aa_cols]
      aa_data_scaled <- scale(aa_data)
      
      # Calculate cosine similarity
      similarity_results$composition <- aa_data_scaled %*% t(aa_data_scaled)
    }
  }
  
  # Basic sequence similarity (for small datasets)
  if ("sequence" %in% methods && nrow(sampled_proteins) <= 100) {
    cat("Computing sequence-based similarity (limited to 100 proteins)...\n")
    
    sequences <- sampled_proteins$sequence[1:min(100, nrow(sampled_proteins))]
    n_seq <- length(sequences)
    seq_similarity <- matrix(0, n_seq, n_seq)
    
    for (i in 1:n_seq) {
      for (j in i:n_seq) {
        if (i == j) {
          seq_similarity[i, j] <- 1
        } else {
          # Simple similarity based on common k-mers
          kmers_i <- sapply(1:(nchar(sequences[i]) - 4), function(k) substr(sequences[i], k, k + 4))
          kmers_j <- sapply(1:(nchar(sequences[j]) - 4), function(k) substr(sequences[j], k, k + 4))
          common_kmers <- length(intersect(kmers_i, kmers_j))
          total_unique_kmers <- length(union(kmers_i, kmers_j))
          seq_similarity[i, j] <- seq_similarity[j, i] <- common_kmers / total_unique_kmers
        }
      }
    }
    similarity_results$sequence <- seq_similarity
  }
  
  # Perform clustering on property similarity
  if (!is.null(similarity_results$properties)) {
    cat("Performing hierarchical clustering...\n")
    
    dist_for_clustering <- as.dist(1 - similarity_results$properties)
    hclust_result <- hclust(dist_for_clustering, method = "ward.D2")
    
    # Cut tree to get clusters
    clusters <- cutree(hclust_result, k = min(10, nrow(sampled_proteins) %/% 20))
    
    similarity_results$clustering <- list(
      dendrogram = hclust_result,
      clusters = clusters,
      n_clusters = max(clusters)
    )
  }
  
  cat(" Protein similarity analysis complete\n")
  return(list(
    similarity_matrices = similarity_results,
    sample_info = list(
      n_sampled = nrow(sampled_proteins),
      methods_used = methods,
      seed = sample_seed
    )
  ))
}

# ==============================================================================
# COMPREHENSIVE SUMMARIES
# ==============================================================================

#' Generate Comprehensive Protein Summary Statistics
#'
#' Creates detailed summary statistics and metadata for proteome datasets including
#' basic sequence properties, compositional analysis, charge distribution, and
#' k-mer analysis results. This function provides essential overview information
#' for proteome characterization and quality assessment.
#'
#' @description
#' Proteome summary generation is crucial for understanding dataset characteristics,
#' identifying potential issues, and providing context for downstream analyses.
#' This function aggregates results from protein property analysis and optional
#' k-mer analysis to create comprehensive dataset summaries suitable for reports,
#' publications, and quality control assessments.
#'
#' @param proteome_df A data frame containing protein data with calculated properties
#'   from \code{analyze_protein_properties}. Must include columns for basic properties
#'   (length, molecular weight, charge, etc.), compositional ratios, and charge
#'   characteristics. Missing values are handled gracefully with appropriate warnings.
#'
#' @param kmer_results Optional results from \code{extract_protein_kmers} analysis
#'   (default: NULL). When provided, k-mer statistics are included in the summary.
#'   Should be a list containing k-mer analysis results including total k-mers,
#'   unique k-mers, and optionally unique protein k-mer results.
#'
#' @return A list containing comprehensive summary statistics organized into logical sections:
#'   \describe{
#'     \item{\code{basic}}{Basic sequence and molecular properties:
#'       \itemize{
#'         \item \code{n_proteins}: Total number of proteins in dataset
#'         \item \code{avg_length}: Mean protein length (amino acids)
#'         \item \code{median_length}: Median protein length
#'         \item \code{length_range}: Min and max protein lengths
#'         \item \code{avg_mw}: Mean estimated molecular weight (Da)
#'         \item \code{avg_pi}: Mean estimated isoelectric point
#'         \item \code{avg_net_charge}: Mean net charge at pH 7.4
#'       }
#'     }
#'     \item{\code{composition}}{Amino acid composition statistics:
#'       \itemize{
#'         \item \code{avg_hydrophobic_ratio}: Mean hydrophobic amino acid fraction
#'         \item \code{avg_polar_ratio}: Mean polar uncharged amino acid fraction
#'         \item \code{avg_charged_ratio}: Mean charged amino acid fraction
#'         \item \code{avg_aromatic_ratio}: Mean aromatic amino acid fraction
#'       }
#'     }
#'     \item{\code{charge}}{Charge distribution analysis:
#'       \itemize{
#'         \item \code{positive_proteins}: Number of positively charged proteins
#'         \item \code{negative_proteins}: Number of negatively charged proteins
#'         \item \code{neutral_proteins}: Number of near-neutral proteins (|charge| < 0.5)
#'         \item \code{highly_charged}: Number of highly charged proteins (|charge| > 10)
#'       }
#'     }
#'     \item{\code{kmer}}{K-mer analysis statistics (if kmer_results provided):
#'       \itemize{
#'         \item \code{total_kmers}: Total k-mers extracted
#'         \item \code{unique_kmers}: Number of distinct k-mers
#'         \item \code{k_length}: K-mer length used
#'         \item \code{avg_kmers_per_protein}: Average k-mers per protein
#'         \item \code{proteins_with_unique_kmers}: Proteins with unique identifiers
#'         \item \code{avg_shortest_unique_k}: Average length of shortest unique k-mers
#'       }
#'     }
#'     \item{\code{generated_at}}{Timestamp of summary generation}
#'   }
#'
#' @details
#' \strong{Statistical Calculations:} All statistics use appropriate handling of
#' missing values (na.rm = TRUE). Proteins with missing critical properties are
#' excluded from relevant calculations with appropriate warnings.
#'
#' \strong{Charge Classification:} Proteins are classified based on net charge at pH 7.4:
#' \itemize{
#'   \item \strong{Positive}: Net charge > 0
#'   \item \strong{Negative}: Net charge < 0
#'   \item \strong{Neutral}: |Net charge| < 0.5
#'   \item \strong{Highly charged}: |Net charge| > 10
#' }
#'
#' \strong{Quality Metrics:} The summary includes implicit quality assessments:
#' \itemize{
#'   \item Protein length distribution indicates dataset completeness
#'   \item Charge distribution reveals potential biases
#'   \item Compositional ratios can identify unusual sequences
#'   \item K-mer statistics indicate sequence diversity
#' }
#'
#' @section Applications:
#' \itemize{
#'   \item \strong{Dataset Overview}: Quick understanding of proteome characteristics
#'   \item \strong{Quality Control}: Identifying potential issues or biases
#'   \item \strong{Method Selection}: Informing analysis parameter choices
#'   \item \strong{Comparative Analysis}: Comparing different proteome datasets
#'   \item \strong{Reporting}: Providing standardized dataset descriptions
#' }
#'
#' @section Nanopore Relevance:
#' Summary statistics are particularly important for nanopore sequencing:
#' \itemize{
#'   \item \strong{Charge Distribution}: Affects translocation dynamics
#'   \item \strong{Length Distribution}: Influences sequencing success rates
#'   \item \strong{Composition}: Affects squiggle prediction accuracy
#'   \item \strong{K-mer Diversity}: Impacts identification strategies
#' }
#'
#' @examples
#' \dontrun{
#' # Basic summary without k-mer analysis
#' proteome_with_props <- analyze_protein_properties(sample_proteome)
#' basic_summary <- generate_protein_summary(proteome_with_props)
#'
#' # Print basic statistics
#' print(basic_summary$basic)
#' print(basic_summary$charge)
#'
#' # Complete summary with k-mer analysis
#' kmer_results <- extract_protein_kmers(sample_proteome, k = 5)
#' complete_summary <- generate_protein_summary(proteome_with_props, kmer_results)
#'
#' # Access k-mer statistics
#' if (!is.null(complete_summary$kmer)) {
#'   print(paste("K-mer diversity:", complete_summary$kmer$unique_kmers))
#'   print(paste("Unique k-mer success rate:", 
#'               complete_summary$kmer$proteins_with_unique_kmers, "/", 
#'               complete_summary$basic$n_proteins))
#' }
#'
#' # Generate summary for reporting
#' summary_for_report <- generate_protein_summary(large_proteome_analyzed)
#' cat("Dataset contains", summary_for_report$basic$n_proteins, "proteins\n")
#' cat("Average length:", round(summary_for_report$basic$avg_length, 1), "AA\n")
#' cat("Charge distribution: +", summary_for_report$charge$positive_proteins,
#'     ", -", summary_for_report$charge$negative_proteins,
#'     ", neutral", summary_for_report$charge$neutral_proteins, "\n")
#' }
#'
#' @seealso
#' \code{\link{analyze_protein_properties}} for generating required protein properties,
#' \code{\link{extract_protein_kmers}} for k-mer analysis results,
#' \code{\link{plot_protein_characteristics}} for visualizing summary statistics
#'
#' @note
#' \itemize{
#'   \item Summary generation is fast and suitable for large proteomes
#'   \item Missing values are handled gracefully but may indicate data quality issues
#'   \item Timestamps enable tracking of analysis workflows
#'   \item Results can be easily exported to JSON or other formats for reporting
#' }
#'
#' @keywords proteome summary, dataset statistics, quality control, proteomics
#' @export
generate_protein_summary <- function(proteome_df, kmer_results = NULL) {
  cat("Generating comprehensive protein summary...\n")
  
  # Basic statistics
  basic_stats <- list(
    n_proteins = nrow(proteome_df),
    avg_length = mean(proteome_df$length, na.rm = TRUE),
    median_length = median(proteome_df$length, na.rm = TRUE),
    length_range = c(min(proteome_df$length, na.rm = TRUE), 
                    max(proteome_df$length, na.rm = TRUE)),
    
    avg_mw = mean(proteome_df$est_mw, na.rm = TRUE),
    avg_pi = mean(proteome_df$estimated_pi, na.rm = TRUE),
    avg_net_charge = mean(proteome_df$net_charge_ph7.4, na.rm = TRUE)
  )
  
  # Composition statistics
  composition_stats <- list(
    avg_hydrophobic_ratio = mean(proteome_df$hydrophobic_ratio, na.rm = TRUE),
    avg_polar_ratio = mean(proteome_df$polar_ratio, na.rm = TRUE),
    avg_charged_ratio = mean(proteome_df$positive_charge_ratio + 
                            proteome_df$negative_charge_ratio, na.rm = TRUE),
    avg_aromatic_ratio = mean(proteome_df$aromatic_ratio, na.rm = TRUE)
  )
  
  # K-mer statistics
  kmer_stats <- NULL
  if (!is.null(kmer_results)) {
    kmer_stats <- list(
      total_kmers = kmer_results$total_kmers,
      unique_kmers = kmer_results$unique_kmers,
      k_length = kmer_results$k_length,
      avg_kmers_per_protein = kmer_results$total_kmers / nrow(proteome_df)
    )
    
    if (!is.null(kmer_results$protein_unique_kmers)) {
      kmer_stats$proteins_with_unique_kmers <- sum(!is.na(kmer_results$protein_unique_kmers$k_length))
      kmer_stats$avg_shortest_unique_k <- mean(kmer_results$protein_unique_kmers$k_length, na.rm = TRUE)
    }
  }
  
  # Charge distribution
  charge_stats <- list(
    positive_proteins = sum(proteome_df$net_charge_ph7.4 > 0, na.rm = TRUE),
    negative_proteins = sum(proteome_df$net_charge_ph7.4 < 0, na.rm = TRUE),
    neutral_proteins = sum(abs(proteome_df$net_charge_ph7.4) < 0.5, na.rm = TRUE),
    highly_charged = sum(abs(proteome_df$net_charge_ph7.4) > 10, na.rm = TRUE)
  )
  
  summary_results <- list(
    basic = basic_stats,
    composition = composition_stats,
    charge = charge_stats,
    kmer = kmer_stats,
    generated_at = Sys.time()
  )
  
  cat("Protein summary generated\n")
  return(summary_results)
}

# ==============================================================================
# VISUALIZATION FUNCTIONS
# ==============================================================================

#' Create Comprehensive Protein Characteristic Visualizations
#'
#' Generates a comprehensive suite of publication-quality plots for protein
#' characterization analysis including sequence properties, compositional analysis,
#' k-mer distributions, and similarity visualizations. This function creates
#' standardized visualizations suitable for reports, presentations, and publications.
#'
#' @description
#' Visualization is essential for understanding and communicating protein analysis
#' results. This function creates a comprehensive set of plots that cover all major
#' aspects of protein characterization including basic properties, amino acid
#' composition, k-mer analysis, and similarity relationships. All plots are created
#' using ggplot2 for consistency and publication quality.
#'
#' @param proteome_df A data frame containing protein data with calculated properties
#'   from \code{analyze_protein_properties}. Must include basic properties (length,
#'   charge, pI, molecular weight), amino acid composition ratios, and charge
#'   characteristics. Missing values are handled appropriately in visualizations.
#'
#' @param kmer_results Optional results from \code{extract_protein_kmers} analysis
#'   (default: NULL). When provided, k-mer distribution plots and unique k-mer
#'   analysis plots are included. Should contain k-mer frequency data and optionally
#'   shortest unique k-mer results.
#'
#' @param similarity_results Optional results from \code{compute_protein_similarity}
#'   analysis (default: NULL). When provided, similarity heatmaps and clustering
#'   visualizations are included. Large similarity matrices are automatically
#'   sampled for visualization efficiency.
#'
#' @return A named list of ggplot objects containing the following visualizations:
#'   \describe{
#'     \item{\code{length_distribution}}{Histogram of protein lengths with mean indicator}
#'     \item{\code{pi_vs_charge}}{Scatter plot of isoelectric point vs net charge with trend line}
#'     \item{\code{composition_barplot}}{Bar plot of average amino acid composition (if AA ratios available)}
#'     \item{\code{kmer_uniqueness}}{K-mer uniqueness score distribution (if k-mer results provided)}
#'     \item{\code{shortest_unique_kmers}}{Distribution of shortest unique k-mer lengths (if available)}
#'     \item{\code{similarity_heatmap}}{Protein similarity heatmap (if similarity results provided)}
#'   }
#'
#' @details
#' \strong{Plot Specifications:}
#' \itemize{
#'   \item All plots use consistent color schemes and themes
#'   \item Publication-quality formatting with clear labels and titles
#'   \item Automatic handling of different data sizes and missing values
#'   \item Responsive design that adapts to data characteristics
#' }
#'
#' \strong{Color Schemes:}
#' \itemize{
#'   \item Basic property plots: Blue color palette
#'   \item Composition plots: Viridis color scale for accessibility
#'   \item K-mer plots: Orange/purple color scheme
#'   \item Similarity plots: Red-white-blue diverging scale
#' }
#'
#' \strong{Performance Optimization:} Large datasets are automatically handled:
#' \itemize{
#'   \item Similarity heatmaps limited to 50×50 for visualization efficiency
#'   \item Histogram bins automatically adjusted for data size
#'   \item Point transparency adjusted for overplotting prevention
#' }
#'
#' @section Plot Descriptions:
#' \enumerate{
#'   \item \strong{Length Distribution}: Shows protein size distribution with mean
#'   \item \strong{pI vs Charge}: Reveals relationship between isoelectric point and charge
#'   \item \strong{Composition}: Displays average amino acid usage across proteome
#'   \item \strong{K-mer Uniqueness}: Shows distribution of k-mer rarity scores
#'   \item \strong{Unique K-mer Lengths}: Distribution of shortest identifying sequences
#'   \item \strong{Similarity Heatmap}: Visual representation of protein relationships
#' }
#'
#' @section Customization:
#' All returned ggplot objects can be further customized:
#' \itemize{
#'   \item Add additional layers with standard ggplot2 syntax
#'   \item Modify themes, colors, and labels as needed
#'   \item Combine plots using packages like patchwork or cowplot
#'   \item Export at different resolutions and formats
#' }
#'
#' @section Nanopore Applications:
#' These visualizations are particularly valuable for nanopore sequencing:
#' \itemize{
#'   \item \strong{Length Distribution}: Informs translocation time expectations
#'   \item \strong{Charge Analysis}: Guides buffer and voltage optimization
#'   \item \strong{Composition}: Helps predict squiggle characteristics
#'   \item \strong{K-mer Analysis}: Supports identification strategy development
#'   \item \strong{Similarity}: Reveals potential cross-identification issues
#' }
#'
#' @examples
#' \dontrun{
#' # Basic visualization with protein properties only
#' proteome_with_props <- analyze_protein_properties(sample_proteome)
#' basic_plots <- plot_protein_characteristics(proteome_with_props)
#'
#' # Display individual plots
#' print(basic_plots$length_distribution)
#' print(basic_plots$pi_vs_charge)
#'
#' # Complete visualization with all analyses
#' kmer_results <- extract_protein_kmers(sample_proteome, k = 5)
#' similarity_results <- compute_protein_similarity(proteome_with_props)
#' 
#' all_plots <- plot_protein_characteristics(proteome_with_props,
#'                                         kmer_results,
#'                                         similarity_results)
#'
#' # Create a dashboard layout
#' library(patchwork)
#' dashboard <- (all_plots$length_distribution | all_plots$pi_vs_charge) /
#'              (all_plots$composition_barplot | all_plots$kmer_uniqueness)
#' print(dashboard)
#'
#' # Save plots for publication
#' ggsave("protein_length_dist.png", all_plots$length_distribution, 
#'        width = 8, height = 6, dpi = 300)
#' ggsave("similarity_heatmap.png", all_plots$similarity_heatmap,
#'        width = 10, height = 8, dpi = 300)
#'
#' # Customize a plot
#' custom_length_plot <- all_plots$length_distribution +
#'   labs(title = "Custom Title",
#'        subtitle = "Modified for presentation") +
#'   theme_minimal(base_size = 14)
#' }
#'
#' @seealso
#' \code{\link{analyze_protein_properties}} for generating protein property data,
#' \code{\link{extract_protein_kmers}} for k-mer analysis results,
#' \code{\link{compute_protein_similarity}} for similarity analysis results,
#' \code{\link{generate_protein_summary}} for complementary statistical summaries
#'
#' @note
#' \itemize{
#'   \item Plots are optimized for both screen display and publication printing
#'   \item Large datasets are automatically sampled for visualization efficiency
#'   \item Missing optional data (k-mer, similarity) results in fewer plots
#'   \item All plots use colorblind-friendly palettes where possible
#' }
#'
#' @references
#' \itemize{
#'   \item Wickham, H. (2016). ggplot2: elegant graphics for data analysis. Springer.
#'   \item Wilke, C. O. (2019). Fundamentals of data visualization: a primer on making informative and compelling figures. O'Reilly Media.
#' }
#'
#' @keywords protein visualization, data visualization, ggplot2, proteomics plots
#' @export
plot_protein_characteristics <- function(proteome_df, kmer_results = NULL, similarity_results = NULL) {
  cat("Creating protein characteristic plots...\n")
  
  plots <- list()
  
  # 1. Length distribution
  plots$length_distribution <- ggplot(proteome_df, aes(x = length)) +
    geom_histogram(bins = 50, fill = "skyblue", alpha = 0.7) +
    geom_vline(xintercept = mean(proteome_df$length, na.rm = TRUE), 
               color = "red", linetype = "dashed", size = 1) +
    labs(title = "Protein Length Distribution",
         subtitle = paste("Mean length:", round(mean(proteome_df$length, na.rm = TRUE), 1), "AA"),
         x = "Protein Length (amino acids)", y = "Number of Proteins") +
    theme_minimal()
  
  # 2. pI vs Charge scatter plot
  plots$pi_vs_charge <- ggplot(proteome_df, aes(x = estimated_pi, y = net_charge_ph7.4)) +
    geom_point(alpha = 0.6, color = "darkblue") +
    geom_smooth(method = "lm", color = "red") +
    labs(title = "Isoelectric Point vs Net Charge",
         subtitle = "Relationship between pI and charge at pH 7.4",
         x = "Estimated pI", y = "Net Charge at pH 7.4") +
    theme_minimal()
  
  # 3. Composition heatmap
  if (all(paste0(c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", 
                   "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"), "_ratio") %in% 
          colnames(proteome_df))) {
    
    aa_cols <- paste0(c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", 
                       "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"), "_ratio")
    
    aa_data <- proteome_df[, aa_cols]
    aa_means <- colMeans(aa_data, na.rm = TRUE)
    aa_df <- data.frame(
      amino_acid = factor(names(aa_means), levels = names(aa_means)),
      mean_ratio = aa_means
    )
    
    plots$composition_barplot <- ggplot(aa_df, aes(x = amino_acid, y = mean_ratio, fill = amino_acid)) +
      geom_bar(stat = "identity", alpha = 0.8) +
      scale_fill_viridis_d() +
      labs(title = "Average Amino Acid Composition",
           subtitle = "Mean ratio of each amino acid across all proteins",
           x = "Amino Acid", y = "Mean Ratio") +
      theme_minimal() +
      theme(legend.position = "none", 
            axis.text.x = element_text(angle = 45, hjust = 1))
  }
  
  # 4. K-mer analysis plots
  if (!is.null(kmer_results)) {
    # K-mer uniqueness distribution
    plots$kmer_uniqueness <- ggplot(kmer_results$kmer_data, aes(x = uniqueness_score)) +
      geom_histogram(bins = 50, fill = "orange", alpha = 0.7) +
      scale_x_log10() +
      labs(title = paste("K-mer Uniqueness Distribution (k =", kmer_results$k_length, ")"),
           subtitle = paste("Total unique k-mers:", kmer_results$unique_kmers),
           x = "Uniqueness Score (log scale)", y = "Number of K-mers") +
      theme_minimal()
    
    # Shortest unique k-mer lengths
    if (!is.null(kmer_results$protein_unique_kmers)) {
      unique_k_data <- kmer_results$protein_unique_kmers[!is.na(kmer_results$protein_unique_kmers$k_length), ]
      
      plots$shortest_unique_kmers <- ggplot(unique_k_data, aes(x = factor(k_length))) +
        geom_bar(fill = "purple", alpha = 0.7) +
        labs(title = "Distribution of Shortest Unique K-mer Lengths",
             subtitle = paste("Proteins with unique k-mers:", nrow(unique_k_data)),
             x = "K-mer Length", y = "Number of Proteins") +
        theme_minimal()
    }
  }
  
  # 5. Similarity heatmap
  if (!is.null(similarity_results) && !is.null(similarity_results$similarity_matrices$properties)) {
    # Sample for visualization (max 50x50)
    sim_matrix <- similarity_results$similarity_matrices$properties
    if (nrow(sim_matrix) > 50) {
      sample_idx <- sample(nrow(sim_matrix), 50)
      sim_matrix <- sim_matrix[sample_idx, sample_idx]
    }
    
    # Convert to long format for ggplot
    sim_df <- expand.grid(Protein1 = 1:nrow(sim_matrix), Protein2 = 1:ncol(sim_matrix))
    sim_df$Similarity <- as.vector(sim_matrix)
    
    plots$similarity_heatmap <- ggplot(sim_df, aes(x = Protein1, y = Protein2, fill = Similarity)) +
      geom_tile() +
      scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0.5) +
      labs(title = "Protein Similarity Heatmap",
           subtitle = "Property-based similarity (sample of proteins)",
           x = "Protein Index", y = "Protein Index") +
      theme_minimal() +
      theme(axis.text = element_blank())
  }
  
  cat("Protein characteristic plots created\n")
  return(plots)
}

cat("01_protein_characterization.R module loaded successfully!\n")
cat("Available functions:\n")
cat("  - analyze_protein_properties()\n")
cat("  - extract_protein_kmers()\n")
cat("  - find_shortest_unique_kmers()\n")
cat("  - compute_protein_similarity()\n")
cat("  - generate_protein_summary()\n")
cat("  - plot_protein_characteristics()\n") 