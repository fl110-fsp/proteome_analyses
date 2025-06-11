#' features.R - Protein Feature Calculation
#'
#' Functions to compute physicochemical features for each protein, such as net charge at physiological pH and isoelectric point (pI).
#' These features are useful for downstream analyses, including clustering, visualization, and functional inference.
#'
#' The main function, `add_protein_features()`, adds columns for net charge and pI to the proteome data frame.
#'
#' @section Workflow:
#' 1. Computes net charge at pH 7.4 for each protein sequence.
#' 2. Computes isoelectric point (pI) for each protein sequence.
#'
#' @param df_proteome Tibble with proteome data (output of annotation.R).
#' @return Tibble with added feature columns (net_charge, pI).
#' @export
add_protein_features <- function(df_proteome) {
  prot_feats <- df_proteome %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      net_charge = Peptides::charge(sequence, pH = 7.4),
      pI         = Peptides::pI(sequence)
    ) %>%
    dplyr::ungroup()
  return(prot_feats)
} 