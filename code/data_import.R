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
  nix <- grep("ORF|open reading frame|fragment|readthrough", names(proteome), ignore.case = TRUE)
  proteome <- proteome[-nix]
  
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
    dplyr::select(-grouping) %>% 
    dplyr::select(uniprot_id, gene_symbol, sequence, length, description)
  
  return(df_proteome)
  
} 


load_hpa <- function() {
  
  # localization
  message("Downloading HPA location prediction data...")
  s3_object <- "data/hpa_data_2024/subcellular_location_data.tsv"
  bucket <- "ateam-computation"
  temp_file <- tempfile(fileext = ".tsv")
  s3$download_file(Bucket = bucket,
                   Key = s3_object,
                   Filename = temp_file)
  
  hpa_location <- readr::read_delim(temp_file, delim = "\t") %>% 
    dplyr::rename(gene = `Gene name`,
                  ensembl = Gene)
  
  unlink(temp_file)
  
  hpa_location_long <- hpa_location %>%
    tidyr::pivot_longer(
      cols = c(`Main location`, `Additional location`),
      names_to = "location_type",
      values_to = "location"
    ) %>%
    dplyr::filter(!is.na(location)) %>%
    tidyr::separate_rows(location, sep = ";") %>%
    dplyr::mutate(location = stringr::str_trim(location)) %>%
    tidyr::pivot_longer(
      cols = c(Enhanced, Supported, Approved, Uncertain),
      names_to = "reliability_ih",
      values_to = "reliability_locations"
    ) %>%
    dplyr::filter(!is.na(reliability_locations)) %>%
    tidyr::separate_rows(reliability_locations, sep = ";") %>%
    dplyr::mutate(reliability_locations = stringr::str_trim(reliability_locations)) %>%
    dplyr::filter(location == reliability_locations) %>%
    dplyr::select(gene, location, reliability_ih, `Extracellular location`) %>%
    dplyr::mutate(predicted_secreted = dplyr::if_else(
      !is.na(`Extracellular location`) & stringr::str_detect(`Extracellular location`, "secreted"),
      1L, 0L
    )) %>%
    dplyr::distinct() %>%
    # dplyr::rename(gene = Gene) %>%
    dplyr::select(gene, location, reliability_ih, predicted_secreted)
  
  
  return(hpa_location_long)
  
}
