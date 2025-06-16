#' annotation.R - Protein Annotation
#'
#' Functions to annotate the proteome data frame with gene symbols, Entrez IDs, and other biological metadata.
#' Designed to be modular, this script can be extended to include PFAM, HPA, protein class, and other annotation sources.
#'
#' The main function, `annotate_proteome()`, adds columns for Entrez ID and official gene symbol using Bioconductor annotation databases.
#' Additional annotation steps (e.g., PFAM, HPA) should be added as modular functions within this script.
#'
#' @section Workflow:
#' 1. Maps UniProt accessions to Entrez IDs and official gene symbols.
#' 2. (Extendable) Adds further annotation columns as needed.
#'
#' @param df_proteome Tibble with proteome data (output of data_import.R).
#' @return Annotated tibble with additional biological metadata.
#' @export
annotate_proteome <- function(df_proteome) {

  # Entrez and official gene symbol
  unique_uniprot <- unique(df_proteome$uniprot_id)
  map_entrez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "ENTREZID", multiVals = "first")
  map_symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "SYMBOL", multiVals = "first")
  df_proteome <- df_proteome %>%
    dplyr::mutate(
      entrez_id = unname(map_entrez[uniprot_id]),
      official_symbol = unname(map_symbol[uniprot_id])
    ) %>% 
    dplyr::filter(., !is.na(official_symbol)) %>% 
    dplyr::select(-gene_symbol) 

  # Add PFAM/InterPro annotation
  domain_info <- get_protein_domains_biomart(unique(df_proteome$uniprot_id))
  df_proteome <- dplyr::left_join(df_proteome, domain_info, by = c("uniprot_id" = "uniprotswissprot"))

  # Add high-level class annotation
  df_proteome <- df_proteome %>%
    dplyr::mutate(
      protein_class = map_domain_to_class(Description)
    )

  return(df_proteome)
  
}

#' Fetch PFAM/InterPro domain information for UniProt IDs using biomaRt
#'
#' @param uniprot_ids Character vector of UniProt IDs
#' @return Data frame with domain annotations
get_protein_domains_biomart <- function(uniprot_ids) {
  if (!requireNamespace("biomaRt", quietly = TRUE)) stop("Please install the biomaRt package.")
  mart <- biomaRt::useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  results <- biomaRt::getBM(
    attributes = c("uniprotswissprot", "external_gene_name", "pfam"),
    filters = "uniprotswissprot",
    values = uniprot_ids,
    mart = mart
  )

  # Download the mapping file (if not already)
  pfam_gz <- "~/scratch/projects/data/Pfam-A.clans.tsv.gz"
  pfam_tsv <- "~/scratch/projects/data/Pfam-A.clans.tsv"
  if (!file.exists(pfam_gz)) {
    download.file(url = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz", destfile = pfam_gz)
  }
  if (!file.exists(pfam_tsv)) {
    R.utils::gunzip(pfam_gz, destname = pfam_tsv, overwrite = TRUE)
  }

  # Read the mapping
  pfam_map <- read.delim(pfam_tsv, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(pfam_map) <- c("Pfam_ID", "Clan_ID", "Clan_Name", "Pfam_Name", "Description")

  # After getting domain_info with a 'pfam' column
  domain_info <- dplyr::left_join(results, pfam_map, by = c("pfam" = "Pfam_ID"))
  # Now you have a 'Description' column for each PFAM ID

  return(domain_info)
}

#' Map domain descriptions to high-level protein classes
#'
#' @param domain_desc Character vector of domain descriptions
#' @return Character vector of high-level classes
map_domain_to_class <- function(domain_desc) {
  # Example mapping (expand as needed)
  d <- tolower(domain_desc)
  d[grepl("kinase", d)] <- "Kinase"
  d[grepl("transcription factor", d)] <- "Transcription Factor"
  d[grepl("immunoglobulin", d)] <- "Immunoglobulin"
  d[grepl("zinc finger", d)] <- "Zinc Finger"
  d[grepl("g protein-coupled receptor|gpcr", d)] <- "GPCR"
  d[grepl("phosphatase", d)] <- "Phosphatase"
  d[grepl("transferase", d)] <- "Transferase"
  d[grepl("receptor", d) & !grepl("g protein-coupled receptor|gpcr", d)] <- "Receptor"
  d[grepl("channel", d)] <- "Channel"
  d[grepl("enzyme", d)] <- "Enzyme"
  d[is.na(d) | d == ""] <- "Unclassified"
  return(d)
}

#' Filter MMseqs2 results to 1:1 query-target pairs by maximal alignment length (and then percent identity)
#'
#' @param mmseqs_df Data.frame of MMseqs2 results (must have columns: query, target, pident, alnlen)
#' @return Filtered data.frame with only the best hit per query-target pair
filter_mmseqs2_best_hits <- function(mmseqs_df) {
  mmseqs_df <- mmseqs_df %>%
    dplyr::group_by(query, target) %>%
    dplyr::arrange(desc(alnlen), desc(pident), .by_group = TRUE) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
  return(as.data.frame(mmseqs_df))
} 