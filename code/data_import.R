#' data_import.R - Data Import and Preprocessing
#'
#' Contains functions for loading, cleaning, and deduplicating the human proteome FASTA file.
#' Handles removal of unwanted entries (fragments, ORFs, readthroughs), parsing of FASTA headers to extract UniProt accession, gene symbol, and description,
#' and deduplication to keep only the longest sequence per gene or accession.
#'
#' The main function, `import_and_clean_proteome()`, returns a tidy tibble ready for annotation and downstream analysis.
#'
#' @section Workflow:
#' 1. Reads the FASTA file using Biostrings.
#' 2. Removes unwanted/ambiguous protein entries.
#' 3. Extracts and parses metadata from FASTA headers.
#' 4. Deduplicates to retain the longest isoform per gene or accession.
#'
#' @param fasta_file Path to the UniProt FASTA file.
#' @return Tibble with cleaned and deduplicated proteome data.
#' @export
import_and_clean_proteome <- function(fasta_file) {

  proteome <- Biostrings::readAAStringSet(fasta_file)
  orf_idx <- grepl("ORF|open reading frame|fragment|readthrough", names(proteome), ignore.case = TRUE)
  proteome <- proteome[!orf_idx]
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
    dplyr::filter(!grepl("fragment|readthrough|ORF|open reading frame", header, ignore.case = TRUE)) %>%
    dplyr::mutate(grouping = ifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, uniprot_id)) %>%
    dplyr::group_by(grouping) %>%
    dplyr::slice_max(order_by = length, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(-grouping)
  return(df_proteome)
} 