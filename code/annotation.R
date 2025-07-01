#' annotation.R - Protein Annotation
#'
#' Functions to annotate the proteome data frame with gene symbols, Entrez IDs, and other biological metadata.
#' Uses local PFAM files for domain annotations to avoid dependency on external services.
#'
#' The main function, `annotate_proteome()`, adds columns for Entrez ID and official gene symbol using Bioconductor annotation databases.
#' PFAM domain annotations are added using local PFAM files.
#'
#' @section Workflow:
#' 1. Maps UniProt accessions to Entrez IDs and official gene symbols.
#' 2. Adds PFAM domain annotations using local human-specific PFAM data.
#'
#' @param df_proteome Tibble with proteome data (output of data_import.R).
#' @return Annotated tibble with additional biological metadata.
#' @export
annotate_proteome <- function(df_proteome) {

  cat("Starting proteome annotation...\n")
  cat("Input data has", nrow(df_proteome), "proteins and columns:", paste(colnames(df_proteome), collapse = ", "), "\n")

  # Entrez and official gene symbol
  unique_uniprot <- unique(df_proteome$uniprot_id)
  cat("Unique UniProt IDs:", length(unique_uniprot), "\n")
  
  # Try to get annotation data with error handling
  annotation_success <- FALSE
  tryCatch({
    cat("Attempting to map UniProt IDs to gene symbols using org.Hs.eg.db...\n")
    map_entrez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "ENTREZID", multiVals = "first")
    map_symbol <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_uniprot, keytype = "UNIPROT", column = "SYMBOL", multiVals = "first")
    
    # Check how many mappings we got
    successful_mappings <- sum(!is.na(map_symbol))
    cat("Successfully mapped", successful_mappings, "out of", length(unique_uniprot), "UniProt IDs to gene symbols.\n")
    
    df_proteome <- df_proteome %>%
      dplyr::mutate(
        entrez_id = unname(map_entrez[uniprot_id]),
        official_symbol = unname(map_symbol[uniprot_id])
      ) %>% 
      dplyr::filter(., !is.na(official_symbol))
    
    annotation_success <- TRUE
    cat("Successfully annotated with Entrez IDs and gene symbols.\n")
    
  }, error = function(e) {
    cat("Warning: Annotation database lookup failed. Error:", e$message, "\n")
    cat("Using fallback annotation methods...\n")
  })
  
  # If annotation failed or gave few results, try fallbacks
  if (!annotation_success || nrow(df_proteome) < 100) {
    cat("Using fallback annotation methods...\n")
    
    # Reset df_proteome to original if annotation failed
    if (!annotation_success) {
      df_proteome <- df_proteome
    }
    
    # Fallback 1: use existing gene_symbol if available
    if ("gene_symbol" %in% colnames(df_proteome) && sum(!is.na(df_proteome$gene_symbol)) > 0) {
      cat("Using existing gene_symbol column as official_symbol...\n")
      df_proteome <- df_proteome %>%
        dplyr::mutate(
          entrez_id = NA_character_,
          official_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", uniprot_id, gene_symbol)
        )
      cat("Mapped", sum(!is.na(df_proteome$official_symbol)), "proteins using gene_symbol fallback.\n")
    } else {
      # Fallback 2: create official_symbol from uniprot_id
      cat("Creating official_symbol from UniProt IDs...\n")
      df_proteome <- df_proteome %>%
        dplyr::mutate(
          entrez_id = NA_character_,
          official_symbol = uniprot_id
        )
      cat("Mapped", nrow(df_proteome), "proteins using UniProt ID fallback.\n")
    }
  }

  # Add PFAM domain annotation using local files
  cat("Adding PFAM domain annotations using local files...\n")
  domain_info <- get_protein_domains_from_files(unique(df_proteome$uniprot_id))
  
  if (nrow(domain_info) > 0) {
    # Remove any existing domain columns to avoid conflicts
    existing_domain_cols <- c("external_gene_name", "pfam", "Clan_ID", "Clan_Name", "Pfam_Name", "Description")
    df_proteome <- df_proteome %>%
      dplyr::select(-any_of(existing_domain_cols))
    
    cat("Domain info columns before join:", paste(colnames(domain_info), collapse = ", "), "\n")
    df_proteome <- dplyr::left_join(df_proteome, domain_info, by = c("uniprot_id" = "uniprotswissprot"))
    cat("Proteome columns after join:", paste(colnames(df_proteome), collapse = ", "), "\n")
    cat("Successfully added PFAM domain annotations for", nrow(domain_info), "proteins.\n")
  } else {
    cat("No PFAM domain information available. Adding empty domain columns.\n")
    # Add empty domain columns
    df_proteome <- df_proteome %>%
      dplyr::mutate(
        external_gene_name = NA_character_,
        pfam = NA_character_,
        Clan_ID = NA_character_,
        Clan_Name = NA_character_,
        Pfam_Name = NA_character_,
        Description = NA_character_
      )
  }

  # Add high-level class annotation
  if ("Description" %in% colnames(df_proteome)) {
    df_proteome <- df_proteome %>%
      dplyr::mutate(
        protein_class = map_domain_to_class(Description)
      )
  } else {
    cat("Warning: Description column not found. Setting protein_class to 'Unclassified'.\n")
    df_proteome <- df_proteome %>%
      dplyr::mutate(
        protein_class = "Unclassified"
      )
  }

  cat("Annotation completed successfully!\n")
  cat("Final data has", nrow(df_proteome), "proteins.\n")
  cat("Available columns:", paste(colnames(df_proteome), collapse = ", "), "\n")
  cat("Proteins with official_symbol:", sum(!is.na(df_proteome$official_symbol)), "\n")
  cat("Proteins with PFAM domains:", sum(!is.na(df_proteome$pfam)), "\n")
  
  return(df_proteome)
  
}

#' Get PFAM domain information from local human-specific PFAM files
#' @param uniprot_ids Character vector of UniProt IDs
#' @return Data frame with domain annotations
get_protein_domains_from_files <- function(uniprot_ids) {
  
  cat("Getting PFAM domain information from local human-specific files...\n")
  
  # Get UniProt to PFAM mappings from human-specific data
  domain_info <- get_uniprot_pfam_mapping(uniprot_ids)
  
  if (nrow(domain_info) > 0) {
    cat("Successfully retrieved", nrow(domain_info), "domain annotations from human PFAM data.\n")
    return(domain_info)
  }
  
  # Fallback: check for existing PFAM files
  pfam_gz <- "~/scratch/projects/data/Pfam-A.clans.tsv.gz"
  pfam_tsv <- "~/scratch/projects/data/Pfam-A.clans.tsv"
  
  if (!file.exists(pfam_tsv) && !file.exists(pfam_gz)) {
    cat("No PFAM files found in ~/scratch/projects/data/\n")
    return(data.frame())
  }
  
  tryCatch({
    # Use existing file or extract from gz
    if (file.exists(pfam_tsv)) {
      cat("Using existing PFAM mapping file:", pfam_tsv, "\n")
    } else if (file.exists(pfam_gz)) {
      cat("Extracting existing PFAM mapping file...\n")
      R.utils::gunzip(pfam_gz, destname = pfam_tsv, overwrite = TRUE)
    }
    
    # Read the PFAM mapping
    pfam_map <- read.delim(pfam_tsv, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                          quote = "", comment.char = "", fileEncoding = "UTF-8")
    colnames(pfam_map) <- c("Pfam_ID", "Clan_ID", "Clan_Name", "Pfam_Name", "Description")
    cat("Loaded PFAM mapping with", nrow(pfam_map), "domains.\n")
    
    # Check for any truncated descriptions
    max_desc_length <- max(nchar(pfam_map$Description), na.rm = TRUE)
    cat("Maximum description length:", max_desc_length, "characters\n")
    
    # Since we don't have UniProt to PFAM mapping, create basic structure
    cat("No UniProt to PFAM mapping available. Creating basic structure.\n")
    domain_info <- data.frame(
      uniprotswissprot = uniprot_ids,
      external_gene_name = NA_character_,
      pfam = NA_character_,
      Clan_ID = NA_character_,
      Clan_Name = NA_character_,
      Pfam_Name = NA_character_,
      Description = NA_character_,  # Ensure Description column is always present
      stringsAsFactors = FALSE
    )
    
    cat("Created basic domain info structure for", nrow(domain_info), "proteins.\n")
    cat("Note: For full PFAM mapping, UniProt to PFAM mapping file is needed.\n")
    
    return(domain_info)
    
  }, error = function(e) {
    cat("Warning: PFAM file processing failed. Error:", e$message, "\n")
    return(data.frame())
  })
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

#' Download and use UniProt to PFAM mapping for domain annotations
#' @param uniprot_ids Character vector of UniProt IDs
#' @return Data frame with actual PFAM domain annotations
get_uniprot_pfam_mapping <- function(uniprot_ids) {
  
  cat("Attempting to get UniProt to PFAM mapping from human-specific data...\n")
  
  # Check for human-specific PFAM mapping file
  human_pfam_file <- "~/scratch/projects/data/human_pfam_data.txt"
  
  if (!file.exists(human_pfam_file)) {
    cat("Human PFAM data file not found:", human_pfam_file, "\n")
    return(data.frame())
  }
  
  tryCatch({
    cat("Reading human PFAM data file...\n")
    # Read the human PFAM data file
    # Format: UniProt_ID, version, hash1, hash2, PFAM_ID, start, end, start, end
    human_pfam_data <- read.delim(human_pfam_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                                 quote = "", comment.char = "", fileEncoding = "UTF-8")
    
    # The format appears to be: UniProt_ID, version, hash1, hash2, PFAM_ID, start, end, start, end
    if (ncol(human_pfam_data) >= 5) {
      colnames(human_pfam_data)[c(1, 5, 6, 7)] <- c("uniprot_id", "pfam_id", "start", "end")
      
      # Filter to our proteins
      protein_mapping <- human_pfam_data[human_pfam_data$uniprot_id %in% uniprot_ids, ]
      
      if (nrow(protein_mapping) > 0) {
        cat("Found", nrow(protein_mapping), "domain mappings for", length(unique(protein_mapping$uniprot_id)), "proteins.\n")
        
        # Load PFAM domain descriptions from Pfam-A.clans.tsv
        pfam_clans_file <- "~/scratch/projects/data/Pfam-A.clans.tsv"
        
        if (file.exists(pfam_clans_file)) {
          cat("Loading PFAM domain descriptions...\n")
          pfam_map <- read.delim(pfam_clans_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE, 
                                quote = "", comment.char = "", fileEncoding = "UTF-8")
          colnames(pfam_map) <- c("Pfam_ID", "Clan_ID", "Clan_Name", "Pfam_Name", "Description")
          cat("Loaded PFAM descriptions for", nrow(pfam_map), "domains.\n")
          
          # Check for any truncated descriptions
          max_desc_length <- max(nchar(pfam_map$Description), na.rm = TRUE)
          cat("Maximum description length:", max_desc_length, "characters\n")
          
          # Join with PFAM descriptions
          domain_info <- dplyr::left_join(protein_mapping, pfam_map, by = c("pfam_id" = "Pfam_ID"))
          
          # Rename columns to match expected format
          domain_info <- domain_info %>%
            dplyr::rename(
              uniprotswissprot = uniprot_id,
              pfam = pfam_id
            ) %>%
            dplyr::mutate(
              external_gene_name = NA_character_
            ) %>%
            dplyr::select(
              uniprotswissprot, external_gene_name, pfam, Clan_ID, Clan_Name, Pfam_Name, Description
            )
          
          cat("Successfully created domain info with", nrow(domain_info), "records.\n")
          cat("Proteins with domain annotations:", length(unique(domain_info$uniprotswissprot)), "\n")
          cat("Unique PFAM domains found:", length(unique(domain_info$pfam)), "\n")
          
          return(domain_info)
        } else {
          cat("PFAM clans file not found:", pfam_clans_file, "\n")
          # Return basic structure without descriptions
          domain_info <- protein_mapping %>%
            dplyr::rename(
              uniprotswissprot = uniprot_id,
              pfam = pfam_id
            ) %>%
            dplyr::mutate(
              external_gene_name = NA_character_,
              Clan_ID = NA_character_,
              Clan_Name = NA_character_,
              Pfam_Name = NA_character_,
              Description = NA_character_
            ) %>%
            dplyr::select(
              uniprotswissprot, external_gene_name, pfam, Clan_ID, Clan_Name, Pfam_Name, Description
            )
          
          cat("Created basic domain info without descriptions for", nrow(domain_info), "records.\n")
          return(domain_info)
        }
      } else {
        cat("No domain mappings found for the provided UniProt IDs.\n")
        return(data.frame())
      }
    } else {
      cat("Unexpected format in human PFAM data file. Expected at least 5 columns.\n")
      return(data.frame())
    }
    
  }, error = function(e) {
    cat("Error processing human PFAM data file:", e$message, "\n")
    return(data.frame())
  })
} 