#' proteome_analysis.R
#'
#' Comprehensive R pipeline for human proteome analysis.
#'
#' This script performs the following steps:
#' 1. Downloads all human protein sequences from UniProt.
#' 2. Cleans and deduplicates the proteome, keeping the longest sequence per gene.
#' 3. Annotates proteins with gene symbol, Entrez ID, and description.
#' 4. Computes overall charge and isoelectric point (pI) for each protein.
#' 5. (Optional) Annotates with subcellular location and protein class.
#' 6. Visualizes charge and pI distributions.
#' 7. Identifies unique n-mers per protein.
#' 8. Analyzes global and all-vs-all sequence similarity.
#' 9. Quantifies k-mer uniqueness and minimal unique peptide length.
#' 10. Characterizes charge landscapes with sliding-window analysis.
#' 11. Provides utilities for k-mer and protein charge/volume traces and visualization.
#'
#' Output files include annotated protein tables, k-mer uniqueness summaries, distance matrices, and charge landscape summaries.
#'
#' @author Diogo M. Camacho
#' @date 2025-06-04

# --------------- Setup ----------------
#' @section Setup:
#' Loads required CRAN and Bioconductor packages, sets up parallelization for downstream analyses.
cran_pkgs <- c("httr", "jsonlite", "dplyr", "tidyr", "ggplot2", "stringdist")
bioc_pkgs <- c("Biostrings", "Peptides", "UniProt.ws", "BiocParallel", "proxy")
for (pkg in cran_pkgs) if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
for (pkg in bioc_pkgs) if (!requireNamespace(pkg, quietly=TRUE)) BiocManager::install(pkg)

library(tidyverse)
library(httr)
library(jsonlite)
library(Biostrings)
library(Peptides)
library(UniProt.ws)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringdist)
library(BiocParallel)
library(proxy)

# Parallel setup
bp_params <- MulticoreParam(workers = parallel::detectCores() - 1)

# --------------- 1. Download Human Proteome ----------------
#' @section Download Human Proteome:
#' Downloads the complete human proteome from UniProt in FASTA format.
#' Removes entries annotated as fragments, readthroughs, ORFs, or open reading frames.
#' Parses FASTA headers to extract UniProt accession, gene symbol, and description.
#' Deduplicates to keep only the longest sequence per gene (or accession if gene symbol is missing).
#' Annotates each entry with Entrez ID and official gene symbol using org.Hs.eg.db.
#' 
#' @return df_proteome: Tibble with columns for header, sequence, length, uniprot_id, gene_symbol, description, entrez_id, and official_symbol.
fasta_url <- "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=organism_id:9606"
fasta_file <- "human_proteome.fasta"
message("Downloading human proteome...")
GET(fasta_url, write_disk(fasta_file, overwrite=TRUE))
proteome <- Biostrings::readAAStringSet(fasta_file)

# Remove entries with 'ORF' or 'open reading frame' in the FASTA names
orf_idx <- grepl("ORF|open reading frame|fragment|readthrough", names(proteome), ignore.case = TRUE)
proteome <- proteome[!orf_idx]
up <- UniProt.ws(taxId = 9606)

df_proteome <- tibble::tibble(
  header = names(proteome),
  sequence = as.character(proteome),
  length = width(proteome)
) %>%
  dplyr::mutate(
    uniprot_id = stringr::str_extract(header, "(?<=\\|)[^|]+(?=\\|)"),
    gene_symbol = stringr::str_extract(header, "(?<=GN=)[^ ]+"),
    description = stringr::str_trim(stringr::str_extract(header, "(?<=\\|)[^|]+_HUMAN\\s+[^O]+")),
    description = ifelse(is.na(description),
                         stringr::str_trim(stringr::str_extract(header, "(?<=\\|)[^|]+_HUMAN\\s+.*?(?=\\sOS=)")),
                         description)
  ) %>%
  # Remove unwanted entries
  dplyr::filter(
    !grepl("fragment|readthrough|ORF|open reading frame", header, ignore.case = TRUE)
  ) %>%
  # Deduplicate: keep only the longest sequence per gene_symbol (or uniprot_id if gene_symbol is NA)
  dplyr::mutate(grouping = ifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, uniprot_id)) %>%
  dplyr::group_by(grouping) %>%
  dplyr::slice_max(order_by = length, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(-grouping)

# Annotate only the unique set
# Vectorize annotation for speed
unique_uniprot <- unique(df_proteome$uniprot_id)
map_entrez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "ENTREZID", multiVals = "first")
map_symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "SYMBOL", multiVals = "first")

df_proteome <- df_proteome %>%
  dplyr::mutate(
    entrez_id = unname(map_entrez[uniprot_id]),
    official_symbol = unname(map_symbol[uniprot_id])
  )

# --------------- 2. Compute Charge & pI ----------------
#' @section Compute Charge & pI:
#' Computes the net charge at pH 7.4 and the isoelectric point (pI) for each protein sequence using the Peptides package.
#' 
#' @return prot_feats: Tibble with added columns net_charge and pI.
prot_feats <- df_proteome %>%
  rowwise() %>%
  mutate(
    net_charge = Peptides::charge(sequence, pH = 7.4),
    pI         = Peptides::pI(sequence)
  ) %>%
  ungroup()



# --------------- 3. Annotate with Location & Class ----------------
#' @section Annotate with Location & Class (Optional):
#' Optionally fetches subcellular location, function, and domain annotations from UniProt.ws for each protein.

# up <- UniProt.ws(taxId = 9606)
# keys <- prot_feats$accession
# cols <- c('SUBCELLULAR_LOCATION','FUNCTION','DOMAIN')
# message('Fetching annotations from UniProt...')
# anno <- UniProt.ws::select(up, keys = keys, columns = cols, keytype = 'UniProtKB')

# batch_size <- 200
# all_keys <- prot_feats$accession
# anno_list <- list()
# 
# for (i in seq(1, length(all_keys), by = batch_size)) {
#   batch_keys <- all_keys[i:min(i + batch_size - 1, length(all_keys))]
#   res <- try(UniProt.ws::select(up, keys = batch_keys, columns = cols, keytype = 'UniProtKB'), silent = TRUE)
#   if (inherits(res, "try-error")) next
#   anno_list[[length(anno_list) + 1]] <- res
# }
# anno <- dplyr::bind_rows(anno_list)
# 
# 
# 
# df_annot <- prot_feats %>%
#   left_join(anno, by = c('uniprot_id' = 'UNIPROTKB'))



# --------------- 4. Visualizations ----------------
#' @section Visualizations:
#' Plots the distribution of isoelectric points (pI) and net charge by subcellular location (if available).

# pI distribution histogram (bins of 0.5)
ggplot(prot_feats, aes(x = pI)) +
  geom_histogram(binwidth = 0.5, boundary = 0) +
  theme_bw() +
  labs(
    title = 'Isoelectric Point Distribution of Human Proteome',
    x     = 'pI',
    y     = 'Protein Count'
  )

# Charge violin by location
# ggplot(prot_feats, aes(x = SUBCELLULAR_LOCATION, y = net_charge)) +
#   geom_violin(trim = TRUE) +
#   theme_bw() +
#   labs(
#     title = 'Net Charge at pH 7.4 by Subcellular Location',
#     x     = 'Location',
#     y     = 'Net Charge'
#   ) +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))



# --------------- 5. Unique k-mer per Protein (n = 5:30) ----------------
#' @section Unique k-mer per Protein:
#' For each protein, identifies the shortest unique k-mer (n-mer) in the range 5-30 that is unique to that protein in the proteome.
#' 
#' @return df_unique: Tibble with columns for unique_kmer and its length (k_len) per protein.
message('Building global k-mer tables (5-30)...')
kmers_global <- list()
for (k in 5:30) {
  kmers_global[[as.character(k)]] <- table(
    unlist(bplapply(prot_feats$sequence, function(s) {
      n <- nchar(s) - k + 1
      if (n > 0) substring(s, 1:n, seq(k, n + k - 1)) else character(0)
    }, BPPARAM = bp_params))
  )
}

df_unique <- prot_feats %>%
  rowwise() %>%
  mutate(
    unique_kmer = {
      for (k in 5:30) {
        kmers <- substring(sequence, 1:(nchar(sequence) - k + 1), k:nchar(sequence))
        idx <- which(kmers_global[[as.character(k)]][kmers] == 1)
        if (length(idx)) return(kmers[idx[1]])
      }
      NA_character_
    },
    k_len = nchar(unique_kmer)
  ) %>% ungroup()



# --------------- 6. All-vs-All Sequence Similarity ----------------
#' @section All-vs-All Sequence Similarity:
#' Computes a distance matrix for a random subset of proteins using Jaccard distance on k-mer sets (k=5) with a length penalty.
#' 
#' @return dist_matrix: Distance matrix for the subset.
# Compute Jaccard distance on k-mer sets (k=5) plus length penalty
generate_jaccard <- function(a, b, k = 5, alpha = 1) {
  sa <- unique(substring(a, 1:(nchar(a) - k + 1), k:nchar(a)))
  sb <- unique(substring(b, 1:(nchar(b) - k + 1), k:nchar(b)))
  j  <- length(intersect(sa, sb)) / length(union(sa, sb))
  len_penalty <- abs(nchar(a) - nchar(b)) / max(nchar(a), nchar(b))
  return(1 - j + alpha * len_penalty)
}

# Example: compute distance matrix for a random subset of 200 proteins
sample_idx <- sample(nrow(df_proteome), 200)
seqs_sub <- df_proteome$sequence[sample_idx]
names(seqs_sub) <- df_proteome$accession[sample_idx]
dist_matrix <- proxy::dist(seqs_sub, generate_jaccard)



# --------------- 7. k-mer Uniqueness Counts (k = 1:20) ----------------
#' @section k-mer Uniqueness Counts:
#' For k from 1 to 20, counts the number of unique and distinct k-mers in the proteome.
#' 
#' @return uniqueness_summary: Tibble summarizing k-mer uniqueness statistics.
message('Counting unique k-mers for k=1:20...')
uniqueness_summary <- tibble(k = 1:20) %>%
  rowwise() %>%
  mutate(
    total_kmers  = sum(nchar(df_proteome$sequence) - k + 1 > 0),
    distinct     = {
      all_k <- unlist(bplapply(df_proteome$sequence, function(s) {
        n <- nchar(s) - k + 1
        if (n > 0) substring(s, 1:n, seq(k, n + k - 1)) else character(0)
      }, BPPARAM = bp_params))
      length(unique(all_k))
    },
    unique_count = {
      tbl <- table(unlist(bplapply(df_proteome$sequence, function(s) {
        n <- nchar(s) - k + 1
        if (n > 0) substring(s, 1:n, seq(k, n + k - 1)) else character(0)
      }, BPPARAM = bp_params)))
      sum(tbl == 1)
    }
  )



# --------------- 8. Unique k-mer Counts per Protein ----------------
#' @section Unique k-mer Counts per Protein:
#' For each protein, counts the number of unique k-mers of the minimal unique length.
#' 
#' @return df_unique_counts: Tibble with n_unique_kmers per protein.
message('Counting number of unique k-mers per protein...')
df_unique_counts <- df_unique %>%
  rowwise() %>%
  mutate(
    n_unique_kmers = {
      k <- k_len
      if (is.na(k) || k < 1) return(0)
      kmers <- substring(sequence, 1:(nchar(sequence) - k + 1), k:nchar(sequence))
      sum(kmers_global[[as.character(k)]][kmers] == 1)
    }
  ) %>%
  ungroup()



# --------------- 9. Charge Landscape Analysis ----------------
#' @section Charge Landscape Analysis:
#' Performs a sliding window analysis of charge for proteins with near-neutral net charge.
#' 
#' @return df_charge_windows: Tibble summarizing max and min window charge per protein.
sliding_charge <- function(seq, w = 50, pH = 7.4) {
  n <- nchar(seq)
  sapply(seq(1, n - w + 1), function(i) Peptides::charge(substr(seq, i, i + w - 1), pH))
}

df_zero <- df_proteome %>% filter(abs(net_charge) < 1)
windows <- bplapply(df_zero$sequence, sliding_charge, BPPARAM = bp_params)

df_charge_windows <- tibble(
  accession = df_zero$accession,
  max_pos   = sapply(windows, max),
  max_neg   = sapply(windows, min)
)



# --------------- Save Outputs ----------------
write.csv(df_proteome, 'protein_charge_pi_annotations.csv', row.names = FALSE)
write.csv(df_unique, 'protein_unique_kmers.csv', row.names = FALSE)
write.csv(df_unique_counts, 'protein_unique_kmer_counts.csv', row.names = FALSE)
write.csv(as.data.frame(dist_matrix), 'subset_distance_matrix.csv', row.names = TRUE)
write.csv(uniqueness_summary, 'kmer_uniqueness_summary.csv', row.names = FALSE)
write.csv(df_charge_windows, 'charge_landscape_summary.csv', row.names = FALSE)

message('Pipeline complete.')

# --------------- Utility: Charge and Side Chain Trace for k-mers ----------------
#' @section Utility Functions:
#' Provides functions to compute per-residue charge and side chain volume for k-mers, and to return these as a tibble.
#
#' @param kmer Character string, amino acid sequence of the k-mer.
#' @param pH Numeric, pH at which to compute charge (default 7.4).
#' @return Tibble with columns: position, aa, charge, sidechain_volume.

# Side chain volumes (Å^3), from Wikipedia
aa_sidechain_volume <- c(
  "A" =  67, "C" = 86, "D" = 91, "E" = 109,  "F" = 135, "G" = 48, 
  "H" = 118, "I" = 124, "K" = 135, "L" = 124, "M" = 124, "N" = 96, "P" = 90,
  "Q" = 114, "R" = 148, "S" = 73,
  "T" = 93, "V" = 105, "W" = 163, "Y" = 141
)

# Function to get charge for a single amino acid at a given pH
# pKa values for side chains (from Wikipedia)
aa_charge <- function(aa, pH = 7.4) {
  pKa_sidechain <- c(
    "C" = 8.55, "D" = 3.67, "E" = 4.25, "H" = 6.54, "K" = 10.40, "R" = 12.30, "Y" = 9.84
  )
  charge <- 0
  if (aa %in% c("D", "E")) {
    charge <- -1 / (1 + 10^(pH - pKa_sidechain[aa]))
  } else if (aa %in% c("K", "R", "H")) {
    charge <- 1 / (1 + 10^(pKa_sidechain[aa] - pH))
  } else if (aa %in% c("C", "Y")) {
    charge <- -1 / (1 + 10^(pH - pKa_sidechain[aa]))
  }
  return(charge)
}

# Function to get charge trace for a k-mer
kmer_charge_trace <- function(kmer, pH = 7.4) {
  sapply(strsplit(kmer, "")[[1]], aa_charge, pH = pH)
}

# Function to get side chain volume trace for a k-mer
kmer_sidechain_trace <- function(kmer) {
  sapply(strsplit(kmer, "")[[1]], function(aa) aa_sidechain_volume[aa])
}

# Function to get both traces as a tibble
tibble_kmer_trace <- function(kmer, pH = 7.4) {
  aa_seq <- strsplit(kmer, "")[[1]]
  tibble::tibble(
    position = seq_along(aa_seq),
    aa = aa_seq,
    charge = sapply(aa_seq, aa_charge, pH = pH),
    sidechain_volume = sapply(aa_seq, function(aa) aa_sidechain_volume[aa])
  )
}

# Example usage:
# tibble_kmer_trace("ACDEK")

#' @describeIn Utility Functions
#' Computes the charge for a single amino acid at a given pH.
#' @param aa Single-letter amino acid code.
#' @return Numeric charge value.

# --------------- Utility: Sliding k-mer Trace for Protein Sequence ----------------
#' @section Sliding k-mer Trace for Protein Sequence:
#' For a given protein sequence, slides a window of size k along the sequence and computes the charge and side chain volume trace for each window.
#' 
#' @param symbol Gene symbol or identifier for the protein.
#' @param protein_seq Amino acid sequence of the protein.
#' @param k Integer, window size.
#' @param pH Numeric, pH at which to compute charge (default 7.4).
#' @return Tibble with charge/volume trace for all windows, including window positions and gene symbol.

# For a given protein sequence, return a tibble of all k-mer traces (with window positions)
protein_kmer_traces <- function(symbol, protein_seq, k = 5, pH = 7.4) {
  n <- nchar(protein_seq)
  traces <- vector("list", max(0, n - k + 1))
  for (i in seq_len(n - k + 1)) {
    kmer <- substr(protein_seq, i, i + k - 1)
    traces[[i]] <- tibble_kmer_trace(kmer, pH = pH) %>%
      dplyr::mutate(window_start = i, window_end = i + k - 1)
  }
  dplyr::bind_rows(traces) %>% 
    dplyr::mutate(gene_symbol = symbol)
}

# Example usage:
# protein_seq <- "ACDEKLMNPQRSTVWY"
# all_traces <- protein_kmer_traces(protein_seq, k = 5, pH = 7.4)
# print(all_traces)

# To apply to all proteins:
# all_protein_traces <- lapply(df_proteome$sequence, protein_kmer_traces, k = 5, pH = 7.4)
# names(all_protein_traces) <- df_proteome$accession

# Example visualization for a single protein
k <- 9
random_protein <- sample(seq(1, nrow(df_proteome)), 1)
trace_df <- protein_kmer_traces(df_proteome$official_symbol[random_protein], df_proteome$sequence[random_protein], k = k, pH = 7.4)

# Calculate center position for each window
window_charge <- trace_df %>%
  dplyr::group_by(window_start, gene_symbol) %>%
  dplyr::reframe(
    total_charge = sum(charge),
    center_pos = window_start + floor((max(position) - 1) / 2)
  )

# For color mapping, create a column for color based on charge
window_charge <- window_charge %>%
  dplyr::mutate(charge_color = total_charge)

# Plot with color gradient
# We'll use geom_segment to color each segment by its charge
if (nrow(window_charge) > 1) {
  ggplot(window_charge, aes(x = center_pos, y = total_charge, color = charge_color)) +
    geom_line(linewidth = 1) +
    scale_color_gradient2(
      low = "blue",
      mid = "#DDDDDD",
      high = "red",
      midpoint = 0,
      name = "Charge"
    ) +
    labs(
      title = unique(window_charge$gene_symbol),
      x = "Protein Sequence Position",
      y = "Total Charge (per k-mer window)"
    ) +
    theme_minimal()
} else {
  ggplot(window_charge, aes(x = center_pos, y = total_charge)) +
    geom_point(size = 2, color = ifelse(window_charge$total_charge > 0, "red", ifelse(window_charge$total_charge < 0, "blue", "#DDDDDD"))) +
    labs(
      title = unique(window_charge$gene_symbol),
      x = "Protein Sequence Position",
      y = "Total Charge (per k-mer window)"
    ) +
    theme_minimal()
}


