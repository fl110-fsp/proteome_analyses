# nanopore_coverage.R
# Calculate nanopore sequencing coverage and detection for blood proteome
#
# This script provides functions to:
#   1. Calculate molecules per protein in 1 pL
#   2. Estimate reads required to see every protein at least once
#   3. Estimate coverage for a given number of reads
#   4. Repeat after depleting the top 5% most abundant proteins

library(readxl)
library(dplyr)
library(ggplot2)
library(httr)
library(jsonlite)

# Constants
AVOGADRO <- 6.02214076e23 # molecules/mol
PG_PER_G <- 1e12
L_PER_PL <- 1e-12
G_PER_PG <- 1e-12

# ---- User parameters ----
# Loading volume in microliters (uL)
loading_volume_uL <- 50  # Change this value as needed
loading_volume_L <- loading_volume_uL * 1e-6 # microliter range

#' Read protein concentration data
#' @param file Path to Excel file
#' @return tibble with columns: Gene, ENSG_ID, Conc_pg_L
read_protein_conc <- function(file) {
  df <- readxl::read_excel(file)
  df <- df %>%
    dplyr::rename(
      Gene = Gene,
      ENSG_ID = `ENSG ID`,
      Conc_pg_L = `Conc [pg/L]`
    ) %>%
    dplyr::select(Gene, ENSG_ID, Conc_pg_L)
  return(df)
}

#' Calculate number of molecules in loaded volume for each protein
#' @param df Dataframe with Conc_pg_L and est_mw (g/mol)
#' @param loading_volume_L Volume loaded (in liters)
#' @return Dataframe with new column: molecules_per_sample
calc_molecules_per_sample <- function(df, loading_volume_L) {
  avg_MW <- 50000 # g/mol
  df <- df %>%
    mutate(
      MW = ifelse(!is.na(est_mw), est_mw, avg_MW),
      grams_per_sample = Conc_pg_L * G_PER_PG * loading_volume_L,
      moles_per_sample = grams_per_sample / MW,
      molecules_per_sample = moles_per_sample * AVOGADRO
    )
  return(df)
}

#' Coupon collector: expected reads to see every protein at least once
#' @param molecules Vector of molecules per protein (nonzero)
#' @return Expected number of reads
coupon_collector_reads <- function(molecules) {
  molecules <- molecules[!is.na(molecules) & molecules > 0]
  n <- length(molecules)
  if (n == 0) return(NA_real_)
  probs <- molecules / sum(molecules)
  expected_reads <- sum(1 / probs)
  return(expected_reads)
}

#' Coverage: expected fraction of proteins seen with N reads
#' @param molecules Vector of molecules per protein (nonzero)
#' @param N_reads Number of reads
#' @return Expected fraction of proteins observed at least once
expected_coverage <- function(molecules, N_reads) {
  probs <- molecules / sum(molecules)
  # For each protein, probability it is NOT seen in N_reads: (1 - p)^N_reads
  p_not_seen <- (1 - probs)^N_reads
  coverage <- 1 - mean(p_not_seen)
  return(coverage)
}

#' Deplete top X% or top N most abundant proteins by reducing their abundance
#' @param df Dataframe with molecules_per_sample
#' @param top Fraction (0 < top < 1, e.g., 0.05 for top 5%) or integer (number of proteins to deplete, e.g., 10)
#' @param depletion_fraction Fraction to reduce abundance (e.g., 0.9 means reduce by 90%)
#' @return Dataframe with depleted proteins' abundance reduced
remove_top_abundant <- function(df, top = 0.05, depletion_fraction = 0.9) {
  n <- nrow(df)
  if (length(top) != 1 || (!is.numeric(top))) stop("top must be a single numeric value")
  if (top < 1) {
    n_deplete <- ceiling(n * top)
  } else {
    n_deplete <- min(as.integer(top), n)
  }
  # Find indices of top proteins
  idx <- order(df$molecules_per_sample, decreasing = TRUE)[1:n_deplete]
  # Reduce their abundance
  df$molecules_per_sample[idx] <- df$molecules_per_sample[idx] * (1 - depletion_fraction)
  return(df)
}

#' Simulate nanopore detection: highlight new proteins and use molecules_per_sample
#' @param all_df Data frame with columns: Gene, molecules_per_sample, source ("blood" or "unseen")
#' @param N_reads Number of nanopore reads
#' @param detection_threshold Probability threshold for calling a protein detected (e.g., 0.5)
#' @return List with detection probabilities and summary
simulate_detection_with_source <- function(all_df, N_reads = 4e7, detection_threshold = 0.5) {
  probs <- all_df$molecules_per_sample / sum(all_df$molecules_per_sample)
  prob_seen <- 1 - (1 - probs)^N_reads
  all_df$prob_seen <- prob_seen
  detected <- sum(prob_seen > detection_threshold)
  list(
    all_df = all_df,
    detected = detected,
    total = nrow(all_df),
    detection_fraction = detected / nrow(all_df)
  )
}

#' Sensitivity analysis: detection probability for unseen proteins across abundance range
#' @param observed_df Data frame with columns: Gene, molecules_per_sample
#' @param all_genes Vector of all protein gene names (observed + unseen)
#' @param N_reads Number of nanopore reads
#' @param n_points Number of abundance points to sample per protein
#' @return Data frame with columns: Gene, abundance, prob_seen
sensitivity_analysis_unseen <- function(observed_df, all_genes, N_reads = 4e7, n_points = 100) {
  observed_genes <- observed_df$Gene
  unseen_genes <- setdiff(all_genes, observed_genes)
  min_abundance <- min(observed_df$molecules_per_sample, na.rm = TRUE)
  median_abundance <- median(observed_df$molecules_per_sample, na.rm = TRUE)
  # Prepare output
  results <- list()
  for (gene in unseen_genes) {
    abundances <- seq(min_abundance, median_abundance, length.out = n_points)
    for (ab in abundances) {
      # Add this abundance to the observed distribution
      all_abundances <- c(observed_df$molecules_per_sample, ab)
      p_new <- ab / sum(all_abundances)
      prob_seen <- 1 - (1 - p_new)^N_reads
      results[[length(results) + 1]] <- data.frame(Gene = gene, abundance = ab, prob_seen = prob_seen)
    }
  }
  do.call(rbind, results)
}

#' Identify proteins likely to be missed given N reads
#' @param molecules Vector of molecule counts for each protein
#' @param N_reads Number of nanopore reads
#' @param threshold Probability threshold for considering a protein "likely missed" (default 0.1)
#' @return Data frame with columns: Gene, molecules, probability, p_missed, likely_missed
identify_missed_proteins <- function(molecules, N_reads, threshold = 0.1) {
  # Calculate probabilities
  probs <- molecules / sum(molecules)
  
  # Calculate probability of NOT seeing each protein
  p_missed <- (1 - probs)^N_reads
  
  # Create result data frame
  result <- data.frame(
    molecules = molecules,
    probability = probs,
    p_missed = p_missed,
    likely_missed = p_missed > threshold
  )
  
  # Sort by probability of being missed (highest first)
  result <- result[order(result$p_missed, decreasing = TRUE), ]
  
  return(result)
}

#' Identify proteins likely to be missed given N reads (with gene names)
#' @param df Data frame with columns: Gene, molecules_per_sample
#' @param N_reads Number of nanopore reads
#' @param threshold Probability threshold for considering a protein "likely missed" (default 0.1)
#' @return Data frame with columns: Gene, molecules_per_sample, probability, p_missed, likely_missed
identify_missed_proteins_df <- function(df, N_reads, threshold = 0.1) {
  # Calculate probabilities
  probs <- df$molecules_per_sample / sum(df$molecules_per_sample)
  
  # Calculate probability of NOT seeing each protein
  p_missed <- (1 - probs)^N_reads
  
  # Create result data frame
  result <- df %>%
    dplyr::mutate(
      probability = probs,
      p_missed = p_missed,
      likely_missed = p_missed > threshold
    ) %>%
    dplyr::arrange(desc(p_missed))
  
  return(result)
}

#' Generate a predicted squiggle for a protein sequence (hard-coded AA properties, current drop model)
#'
#' This function simulates a nanopore-like squiggle for a protein by sliding a window of size k along the sequence and computing a composite signal from the total charge and total side chain volume in each window.
#' The composite signal is a weighted sum: squiggle = w_charge * total_charge + w_volume * total_volume.
#' The open pore current is normalized to 0; the squiggle represents the drop in current (negative values) as the protein blocks the pore.
#'
#' @param protein_seq Character string, amino acid sequence.
#' @param k Integer, window size.
#' @param w_charge Numeric, weight for charge in the composite signal.
#' @param w_volume Numeric, weight for side chain volume in the composite signal.
#' @return Tibble with columns: window_start, center_pos, total_charge, total_volume, squiggle.
predicted_squiggle <- function(protein_seq, k = 5, w_charge = 1, w_volume = 1) {
  # Hard-coded side chain charges at pH 7.4
  aa_charge <- c(
    A = 0, R = 1, N = 0, D = -1, C = 0, Q = 0, E = -1, G = 0,
    H = 0.1, I = 0, L = 0, K = 1, M = 0, F = 0, P = 0, S = 0,
    T = 0, W = 0, Y = 0, V = 0
  )
  # Hard-coded side chain volumes (Å³)
  aa_sidechain_volume <- c(
    A =  67,  R = 148, N = 96,  D = 91,  C = 86,  Q = 114, E = 109, G = 48,
    H = 118, I = 124, L = 124, K = 135, M = 124, F = 135, P = 90,  S = 73,
    T = 93,  W = 163, Y = 141, V = 105
  )
  
  # Calculate maximum possible values for normalization
  max_charge <- max(abs(aa_charge)) * k  # Maximum charge for a k-mer
  max_volume <- max(aa_sidechain_volume) * k  # Maximum volume for a k-mer
  
  n <- nchar(protein_seq)
  traces <- vector("list", max(0, n - k + 1))
  for (i in seq_len(n - k + 1)) {
    kmer <- substr(protein_seq, i, i + k - 1)
    aa_seq <- strsplit(kmer, "")[[1]]
    charge_vec <- aa_charge[aa_seq]
    volume_vec <- aa_sidechain_volume[aa_seq]
    traces[[i]] <- tibble::tibble(
      window_start = i,
      center_pos = i + floor((k - 1) / 2),
      total_charge = sum(charge_vec, na.rm = TRUE),
      total_volume = sum(volume_vec, na.rm = TRUE)
    )
  }
  window_summary <- dplyr::bind_rows(traces) %>%
    dplyr::mutate(
      squiggle = -1 * (w_charge * total_charge / max_charge + w_volume * total_volume / max_volume) # negative: current drop
    )
  return(window_summary)
}

# Main analysis
protein_file <- "~/projects/fl110_proteome_analyses/data/blood_ms_concentration.xlsx"
df <- read_protein_conc(protein_file)

# molecular weight estimation
df_mw <- df %>% 
  dplyr::left_join(., df_proteome, by = c("Gene" = "official_symbol")) %>% 
  dplyr::select(-external_gene_name, -pfam, -Clan_ID, -Clan_Name, -Pfam_Name, -Description, -protein_class, -uniprot_id) %>% 
  dplyr::distinct() %>% 
  dplyr::mutate(est_mw = length * 110)

# Calculate molecules per sample using actual MWs
# (use MW from BioMart if available, otherwise fallback to avg_MW)
df_mw <- calc_molecules_per_sample(df = df_mw, loading_volume_L = 0.0001) %>% 
  dplyr::mutate(probability_per_sample = molecules_per_sample / sum(molecules_per_sample))



# All proteins
cat("\n--- All proteins ---\n")
cat("Total proteins:", nrow(df_mw), "\n")
cat("Total molecules in loaded volume:", sum(df_mw$molecules_per_sample), "\n")
reads_needed <- coupon_collector_reads(df_mw$molecules_per_sample)
cat("Expected reads to see every protein at least once:", signif(reads_needed, 3), "\n")
reads_40M <- expected_coverage(df_mw$molecules_per_sample, 4e7)
cat("Expected coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M), "\n")



# coverage as reads decrease
inc_reads <- seq(1000000, 1000000000, by = 1000000)
read_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(inc_reads)) {
  
  x <- expected_coverage(molecules = df_mw$molecules_per_sample, N_reads = inc_reads[i]) 
  read_coverage[[i]] <- tibble(number_reads = inc_reads[i],
                               coverage = x)
  
}
read_coverage <- do.call(what = rbind, args = read_coverage)

p1 <- read_coverage %>% 
  ggplot(aes(x = number_reads / 1000000, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of Reads (in millions)", y = "Coverage") + 
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))
ggsave(plot = p1, filename = paste0("figures/", Sys.Date(), "_read-v-coverage.png"), device = "png", width = 11, height = 8)


# coverage as we deplete
inc_reads <- 40000000
dep_range <- seq(1, 500)
deplete_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(dep_range)) {
  
  y <- remove_top_abundant(df = df_mw, top = dep_range[i], depletion_fraction = 1)
  x <- expected_coverage(molecules = y$molecules_per_sample, N_reads = inc_reads) 
  deplete_coverage[[i]] <- tibble(top_depleted = dep_range[i],
                               coverage = x)
  
}
deplete_coverage <- do.call(what = rbind, args = deplete_coverage)

p1 <- deplete_coverage %>% 
  ggplot(aes(x = top_depleted, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of depleted proteins", y = "Coverage") + 
  geom_vline(xintercept = 12, color = "black", lty = 3, lwd = 1) +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))


# coverage as we deplete, with imperfect depletion
inc_reads <- 40000000
dep_range <- seq(1, 500)
incdeplete_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(dep_range)) {
  
  y <- remove_top_abundant(df = df_mw, top = dep_range[i], depletion_fraction = 0.9)
  x <- expected_coverage(molecules = y$molecules_per_sample, N_reads = inc_reads) 
  incdeplete_coverage[[i]] <- tibble(top_depleted = dep_range[i],
                                  coverage = x)
  
}
incdeplete_coverage <- do.call(what = rbind, args = incdeplete_coverage)

p2 <- incdeplete_coverage %>% 
  ggplot(aes(x = top_depleted, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of depleted proteins", y = "Coverage", title = "Imperfect depletion (90%)") + 
  geom_vline(xintercept = 12, color = "black", lty = 3, lwd = 1) +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))

p3 <- p1 + p2
ggsave(plot = p3, filename = paste0("figures/", Sys.Date(), "_protein-depletion.png"), device = "png", width = 11, height = 8)


# Simulate what you have not seen
#
#
# observed_df: your blood/MS data, must have Gene, molecules_per_sample, length, est_mw, etc.
# unseen_df: your reference proteome minus observed, with Gene, length, est_mw, etc.

min_abundance <- min(df_mw$molecules_per_sample, na.rm = TRUE)

allprots_df <- df_proteome %>% dplyr::select(., official_symbol, sequence, length, net_charge, pI) %>% dplyr::distinct()

allprots_df <- allprots_df %>% 
  dplyr::left_join(., df_mw, by = c("official_symbol" = "Gene")) %>% 
  dplyr::select(., official_symbol, sequence = sequence.x, length = length.x, net_charge = net_charge.x, pI = pI.x, Conc_pg_L) %>% 
  dplyr::distinct()

allprots_df <- allprots_df %>% 
  dplyr::mutate(origin = case_when(!is.na(Conc_pg_L) ~ "blood", TRUE ~ "unseen")) %>% 
  dplyr::mutate(Conc_pg_L = replace(Conc_pg_L, is.na(Conc_pg_L), min_abundance)) %>% 
  dplyr::mutate(est_mw = length * 110)

allprots_df <- calc_molecules_per_sample(df = allprots_df, loading_volume_L = 0.0001)

xxx <- simulate_detection_with_source(all_df = allprots_df, N_reads = 40000)



##### OLD CODE #####
# After depleting top 5%
df_depleted <- remove_top_abundant(df, 0.05)
cat("\n--- After depleting top 5% most abundant proteins ---\n")
cat("Total proteins:", nrow(df_depleted), "\n")
cat("Total molecules in loaded volume:", sum(df_depleted$molecules_per_sample), "\n")
reads_needed_depleted <- coupon_collector_reads(df_depleted$molecules_per_sample)
cat("Expected reads to see every protein at least once:", signif(reads_needed_depleted, 3), "\n")
reads_40M_depleted <- expected_coverage(df_depleted$molecules_per_sample, 4e7)
cat("Expected coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M_depleted), "\n")

# Export results as a list for further use if sourced
nanopore_coverage_results <- list(
  all = list(
    n_proteins = nrow(df),
    total_molecules = sum(df$molecules_per_sample),
    reads_needed = reads_needed,
    coverage_40M = reads_40M
  ),
  depleted = list(
    n_proteins = nrow(df_depleted),
    total_molecules = sum(df_depleted$molecules_per_sample),
    reads_needed = reads_needed_depleted,
    coverage_40M = reads_40M_depleted
  )
)

# Minimal test function for UniProt API with a single Ensembl gene ID
# uniprot_api_test <- function(ensg_id = "ENSG00000139618") {
#   base_url <- "https://rest.uniprot.org/uniprotkb/search"
#   query <- ensg_id
#   fields <- "accession,gene_names,mass"
#   url <- paste0(base_url, "?query=", URLencode(query), "&fields=", fields, "&format=json&size=1")
#   cat("Testing UniProt API with URL:\n", url, "\n")
#   resp <- httr::GET(url)
#   cat("Status code:", httr::status_code(resp), "\n")
#   cat("Content:\n")
#   print(httr::content(resp, as = "text"))
# } 