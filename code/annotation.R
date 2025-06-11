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
    )
  # Add PFAM and HPA annotation here as needed (modularize as functions)
  # ...
  return(df_proteome)
} 