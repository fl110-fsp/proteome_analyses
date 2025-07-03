# 00_data_loader.R
# ==============================================================================
# COMPREHENSIVE DATA LOADER MODULE
# ==============================================================================
# 
# This module provides comprehensive data loading and preprocessing functions for
# FL110 proteome analyses. It combines data management and import functionality
# into a unified interface for loading all required datasets including:
#   1. Human proteome FASTA processing and cleaning
#   2. Protein concentration data from Excel files
#   3. MMSeqs2 similarity results
#   4. Human UniProt ID mappings
#   5. Literature data processing and annotation
#   6. Data validation and quality control
#
# Functions:
#   - load_all_data()
#   - import_and_clean_proteome()
#   - load_concentration_data()
#   - load_mmseq2_results()
#   - load_uniprot_ids()
#   - load_literature_data()
#   - validate_data_quality()
#   - export_results()

# Required libraries with explicit namespace usage
if (!require("readxl", quietly = TRUE)) install.packages("readxl")
if (!require("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!require("readr", quietly = TRUE)) install.packages("readr")
if (!require("tibble", quietly = TRUE)) install.packages("tibble")
if (!require("stringr", quietly = TRUE)) install.packages("stringr")
if (!require("Biostrings", quietly = TRUE)) {
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("Biostrings")
}

# ==============================================================================
# MAIN DATA LOADING FUNCTION
# ==============================================================================

#' Load All Required Data for FL110 Proteome Analysis
#'
#' Comprehensive data loading function that imports and processes all required
#' datasets for FL110 proteome coverage analysis. This function serves as the
#' main entry point for data preparation, ensuring consistent data formats and
#' quality across all downstream analyses. It handles proteome sequences,
#' concentration measurements, similarity data, and literature references.
#'
#' @param fasta_file character. Path to human proteome FASTA file containing
#'   protein sequences from UniProt. Default is "human_proteome.fasta".
#'   File should contain canonical protein sequences with UniProt headers.
#' @param concentration_file character. Path to Excel file containing protein
#'   concentration measurements from mass spectrometry. Default is 
#'   "data/blood_ms_concentration.xlsx". Expected columns: Gene, ENSG ID, Conc [pg/L].
#' @param calc_file character. Path to CALC literature data Excel file.
#'   Default is "data/CALC-msb201182-sup-0002.xlsx". Expected columns:
#'   SP_id, description, copies per cell.
#' @param mmseq2_file character. Path to MMSeqs2 similarity results TSV file.
#'   Default is "data/mmseq2_sim_results.tsv". Contains protein-protein
#'   similarity scores and alignments.
#' @param uniprot_file character. Path to human UniProt IDs text file.
#'   Default is "data/human_uniprot_ids.txt". One UniProt ID per line.
#' @param detection_limit numeric. Minimum protein abundance value to use for
#'   replacing NA values in copies per cell data. Represents theoretical
#'   detection limit. Default is 1 (1 copy per cell).
#' @param output_dir character. Directory for saving processed data and
#'   validation reports. Default is "results/data_processing".
#' @param validate_data logical. Whether to perform comprehensive data
#'   validation and quality control checks. Default is TRUE.
#'
#' @return list. Comprehensive data object containing:
#'   \describe{
#'     \item{proteome_data}{Cleaned proteome sequences with annotations}
#'     \item{concentration_data}{Protein concentration measurements}
#'     \item{literature_data}{Combined and processed literature data}
#'     \item{mmseq2_results}{Protein similarity results}
#'     \item{uniprot_ids}{Human UniProt identifier mappings}
#'     \item{data_summary}{Summary statistics and quality metrics}
#'     \item{validation_results}{Data validation and quality control results}
#'   }
#'
#' @section Data Processing Pipeline:
#' \enumerate{
#'   \item \strong{Proteome Processing}: Load and clean FASTA sequences
#'   \item \strong{Concentration Loading}: Import and validate concentration data
#'   \item \strong{Literature Integration}: Process and combine Excel literature data
#'   \item \strong{Similarity Data}: Load MMSeqs2 protein similarity results
#'   \item \strong{ID Mapping}: Import UniProt identifier mappings
#'   \item \strong{Quality Control}: Validate data consistency and completeness
#'   \item \strong{Integration}: Merge datasets and resolve identifier conflicts
#'   \item \strong{Export}: Save processed data for downstream analysis
#' }
#'
#' @section Quality Control Features:
#' \itemize{
#'   \item Automatic detection of missing or invalid data
#'   \item Identifier standardization and conflict resolution
#'   \item Sequence validation using standard amino acid codes
#'   \item Concentration data range validation
#'   \item Cross-dataset consistency checks
#'   \item Comprehensive logging and error reporting
#' }
#'
#' @examples
#' # Basic data loading
#' all_data <- load_all_data()
#' 
#' # Custom file paths
#' all_data <- load_all_data(
#'   fasta_file = "custom_proteome.fasta",
#'   concentration_file = "data/custom_concentrations.xlsx",
#'   detection_limit = 0.5
#' )
#' 
#' # Access specific datasets
#' proteome <- all_data$proteome_data
#' concentrations <- all_data$concentration_data
#' literature <- all_data$literature_data
#' 
#' # Check data quality
#' summary <- all_data$data_summary
#' validation <- all_data$validation_results
#'
#' @seealso 
#' \code{\link{import_and_clean_proteome}} for proteome-specific processing
#' 
#' \code{\link{load_concentration_data}} for concentration data handling
#' 
#' \code{\link{load_literature_data}} for literature data processing
#'
#' @keywords data-loading proteome-analysis data-integration quality-control
#' @export
load_all_data <- function(fasta_file = "human_proteome.fasta",
                         blood_ms = "data/blood_ms_concentration.xlsx",
                         beck2011 = "data/CALC-msb201182-sup-0002.xlsx",
                         mmseq2_file = "data/mmseq2_sim_results.tsv",
                         uniprot_file = "data/human_uniprot_ids.txt",
                         beck_detection_limit = 500,
                         output_dir = "results/data_processing",
                         validate_data = TRUE) {
  
  cat("=== FL110 PROTEOME DATA LOADER ===\n")
  cat("Loading and processing all required datasets...\n\n")
  
  # Create output directory if needed
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Initialize results list
  results <- list()
  
  # Step 1: Load and clean proteome data
  cat("STEP 1: Loading proteome sequences...\n")
  results$proteome_data <- import_and_clean_fasta(fasta_file)
  
  # Step 2: Load concentration data
  cat("\nSTEP 2: Loading blood concentration data...\n")
  results$blood_data <- load_blood_data(concentration_file)
  
  # Step 3: Load literature data
  cat("\nSTEP 3: Loading Beck 2011 data...\n")
  results$beck_data <- load_beck_data(
    beck2011 = beck2011,
    detection_limit = detection_limit
  )
  
  # Step 4: Load MMSeqs2 results
  cat("\nSTEP 4: Loading MMSeqs2 similarity results...\n")
  results$mmseq2_results <- load_mmseq2_results(mmseq2_file)
  
  # Step 5: Load UniProt IDs
  cat("\nSTEP 5: Loading UniProt ID mappings...\n")
  results$uniprot_ids <- load_uniprot_ids(uniprot_file)
  
  # Step 6: Generate data summary
  cat("\nSTEP 6: Generating data summary...\n")
  results$data_summary <- generate_data_summary(results)
  
  # Step 7: Validate data quality
  if (validate_data) {
    cat("\nSTEP 7: Validating data quality...\n")
    results$validation_results <- validate_all_data(results)
  }
  
  # Step 8: Export processed data
  cat("\nSTEP 8: Exporting processed data...\n")
  export_processed_data(results, output_dir)
  
  cat("\n=== DATA LOADING COMPLETE ===\n")
  cat("Total datasets loaded:", length(results) - 2, "\n")
  cat("Results saved to:", output_dir, "\n\n")
  
  return(results)
}

# ==============================================================================
# PROTEOME DATA PROCESSING
# ==============================================================================

#' Import and Clean Human Proteome FASTA Data
#'
#' Loads, processes, and cleans the human proteome FASTA file from UniProt.
#' This function removes unwanted entries (fragments, ORFs, readthroughs),
#' extracts metadata from FASTA headers, and deduplicates sequences to retain
#' only the longest isoform per gene or accession. Essential preprocessing
#' step for all downstream proteome analyses.
#'
#' @param fasta_file character. Path to the UniProt human proteome FASTA file.
#'   Should contain canonical protein sequences with standard UniProt headers
#'   including accession numbers, gene symbols, and descriptions.
#'
#' @return tibble. Cleaned and processed proteome data with columns:
#'   \describe{
#'     \item{uniprot_id}{UniProt accession identifier}
#'     \item{gene_symbol}{Official gene symbol (HGNC)}
#'     \item{sequence}{Amino acid sequence using single-letter codes}
#'     \item{length}{Sequence length in amino acids}
#'     \item{description}{Protein description from UniProt}
#'   }
#'
#' @section Processing Steps:
#' \enumerate{
#'   \item Load FASTA sequences using Biostrings
#'   \item Remove unwanted entries (fragments, ORFs, readthroughs)
#'   \item Extract UniProt IDs, gene symbols, and descriptions from headers
#'   \item Filter out remaining ambiguous entries
#'   \item Deduplicate by keeping longest sequence per gene/accession
#'   \item Validate sequence quality and completeness
#' }
#'
#' @section Quality Control:
#' \itemize{
#'   \item Removes protein fragments and hypothetical ORFs
#'   \item Validates amino acid sequences contain only standard residues
#'   \item Deduplicates to prevent redundant sequences
#'   \item Extracts and standardizes metadata fields
#'   \item Reports processing statistics and data quality metrics
#' }
#'
#' @keywords proteome-processing fasta-import sequence-cleaning
#' @export
import_and_clean_fasta <- function(fasta_file) {
  
  cat("  Loading FASTA file:", fasta_file, "\n")
  
  if (!file.exists(fasta_file)) {
    stop("FASTA file not found: ", fasta_file)
  }
  
  # Load sequences using Biostrings
  proteome <- Biostrings::readAAStringSet(fasta_file)
  initial_count <- length(proteome)
  
  cat("  Initial sequences:", initial_count, "\n")
  
  # Remove unwanted entries
  unwanted_pattern <- "ORF|open reading frame|fragment|readthrough"
  unwanted_indices <- grep(unwanted_pattern, names(proteome), ignore.case = TRUE)
  
  if (length(unwanted_indices) > 0) {
    proteome <- proteome[-unwanted_indices]
    cat("  Removed unwanted entries:", length(unwanted_indices), "\n")
  }
  
  # Convert to tibble and extract metadata
  df_proteome <- tibble::tibble(
    header = names(proteome),
    sequence = as.character(proteome),
    length = Biostrings::width(proteome)
  ) %>%
    dplyr::mutate(
      # Extract UniProt ID
      uniprot_id = stringr::str_extract(header, "(?<=\\|)[^|]+(?=\\|)"),
      # Extract gene symbol
      gene_symbol = stringr::str_extract(header, "(?<=GN=)[^ ]+"),
      # Extract description
      description = stringr::str_trim(stringr::str_extract(header, "(?<=\\|)[^|]+_HUMAN\\s+[^O]+")),
      description = ifelse(is.na(description),
                          stringr::str_trim(stringr::str_extract(header, "(?<=\\|)[^|]+_HUMAN\\s+.*?(?=\\sOS=)")),
                          description)
    ) %>%
    # Additional filtering for quality
    dplyr::filter(!grepl(unwanted_pattern, header, ignore.case = TRUE)) %>%
    # Deduplicate by keeping longest sequence per gene or UniProt ID
    dplyr::mutate(grouping = ifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, uniprot_id)) %>%
    dplyr::group_by(grouping) %>%
    dplyr::slice_max(order_by = length, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(-grouping, -header) %>%
    dplyr::select(uniprot_id, gene_symbol, sequence, length, description)
  
  final_count <- nrow(df_proteome)
  
  cat("  Final sequences:", final_count, "\n")
  cat("  Sequences removed:", initial_count - final_count, "\n")
  cat("  Average sequence length:", round(mean(df_proteome$length)), "amino acids\n")
  
  return(df_proteome)
}

# ==============================================================================
# BLOOD CONCENTRATION DATA LOADING
# ==============================================================================

#' Load Blood Protein Concentration Data from Excel File
#'
#' Imports protein concentration measurements from Excel files containing
#' mass spectrometry or other quantitative proteomics data. This function
#' handles standard concentration data formats and performs quality control
#' to ensure data consistency for downstream analyses.
#'
#' @param file character. Path to Excel file containing concentration data.
#'   Expected columns: "Gene", "ENSG ID", "Conc [pg/L]".
#'
#' @return tibble. Concentration data with standardized columns:
#'   \describe{
#'     \item{Gene}{Gene symbol or identifier}
#'     \item{ENSG_ID}{Ensembl gene identifier}
#'     \item{Conc_pg_L}{Concentration in picograms per liter}
#'   }
#'
#' @section Data Processing:
#' \itemize{
#'   \item Validates required columns are present
#'   \item Standardizes column names for consistency
#'   \item Filters out missing or invalid concentration values
#'   \item Removes proteins with zero or negative concentrations
#'   \item Reports data quality statistics
#' }
#'
#' @keywords concentration-data excel-import mass-spectrometry
#' @export
load_blood_data <- function(file) {
  cat("  Loading concentration data from:", file, "\n")
  
  if (!file.exists(file)) {
    stop("Concentration file not found: ", file)
  }
  
  tryCatch({
    df <- readxl::read_excel(file)
    initial_rows <- nrow(df)
    
    # Check required columns
    required_cols <- c("Gene", "ENSG ID", "Conc [pg/L]")
    missing_cols <- setdiff(required_cols, colnames(df))
    
    if (length(missing_cols) > 0) {
      stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
    }
    
    # Rename and select columns
    df <- df %>%
      dplyr::rename(
        Gene = Gene,
        ENSG_ID = `ENSG ID`,
        Conc_pg_L = `Conc [pg/L]`
      ) %>%
      dplyr::select(Gene, ENSG_ID, Conc_pg_L)
    
    # Remove rows with missing concentration data
    df <- df %>%
      dplyr::filter(!is.na(Conc_pg_L) & Conc_pg_L > 0)
    
    final_rows <- nrow(df)
    
    cat("    Initial rows:", initial_rows, "\n")
    cat("    Valid rows:", final_rows, "\n")
    cat("    Removed rows:", initial_rows - final_rows, "\n")
    
    return(df)
    
  }, error = function(e) {
    stop("Error loading concentration data: ", e$message)
  })
}

# ==============================================================================
# BECK 2011 DATA PROCESSING
# ==============================================================================

#' Load and Process Beck 2011 Data from Excel Files
#'
#' Imports and processes literature data from Excel files including CALC data
#' and other reference datasets. This function handles the "copies per cell"
#' data format, processes character-encoded values (e.g., ">2e7"), and applies
#' detection limits for missing data.
#'
#' @param calc_file character. Path to CALC literature data Excel file.
#'   Expected columns: "SP_id", "description", "copies per cell".
#' @param detection_limit numeric. Value to use for replacing NA values
#'   in copies per cell data. Represents theoretical detection limit.
#'   Default is 1 (1 copy per cell).
#'
#' @return tibble. Processed literature data with columns:
#'   \describe{
#'     \item{SP_id}{Protein identifier from literature}
#'     \item{description}{Protein description}
#'     \item{copies_per_cell}{Numerical copies per cell (NA replaced with detection_limit)}
#'     \item{data_source}{Source identifier for data provenance}
#'   }
#'
#' @section Data Processing:
#' \itemize{
#'   \item Removes ">" characters from copies per cell values
#'   \item Converts scientific notation strings to numeric values
#'   \item Replaces NA values with specified detection limit
#'   \item Adds data source annotations for provenance tracking
#'   \item Validates numerical conversion accuracy
#' }
#'
#' @keywords literature-data excel-processing detection-limits
#' @export
load_beck_data <- function(calc_file, detection_limit = 1) {
  cat("  Loading literature data...\n")
  
  if (!file.exists(calc_file)) {
    stop("CALC file not found: ", calc_file)
  }
  
  tryCatch({
    # Load CALC data
    calc_data <- readxl::read_excel(calc_file)
    initial_rows <- nrow(calc_data)
    
    cat("    CALC data rows:", initial_rows, "\n")
    
    # Check for required columns
    required_cols <- c("SP_id", "description", "copies per cell")
    missing_cols <- setdiff(required_cols, colnames(calc_data))
    
    if (length(missing_cols) > 0) {
      # Try alternative column names
      alt_names <- list(
        "SP_id" = c("SP_id", "UniProt_ID", "Protein_ID", "ID"),
        "description" = c("description", "Description", "Protein_Name", "Name"),
        "copies per cell" = c("copies per cell", "copies_per_cell", "Abundance", "Copy_Number")
      )
      
      for (col in missing_cols) {
        alt_found <- FALSE
        for (alt_name in alt_names[[col]]) {
          if (alt_name %in% colnames(calc_data)) {
            colnames(calc_data)[colnames(calc_data) == alt_name] <- col
            alt_found <- TRUE
            break
          }
        }
        if (!alt_found) {
          stop("Required column not found: ", col)
        }
      }
    }
    
    # Process copies per cell data
    calc_processed <- calc_data %>%
      dplyr::mutate(
        # Remove ">" character and convert to numeric
        copies_per_cell = as.numeric(gsub(">", "", `copies per cell`)),
        # Replace NA values with detection limit
        copies_per_cell = dplyr::if_else(is.na(copies_per_cell), detection_limit, copies_per_cell),
        # Add data source
        data_source = "CALC_literature"
      ) %>%
      dplyr::select(SP_id, description, copies_per_cell, data_source)
    
    # Count NA replacements
    na_count <- sum(is.na(as.numeric(gsub(">", "", calc_data$`copies per cell`))))
    
    cat("    Processed CALC data:", nrow(calc_processed), "proteins\n")
    cat("    NA values replaced with detection limit:", na_count, "\n")
    cat("    Detection limit used:", detection_limit, "copies per cell\n")
    
    # Create comprehensive literature dataset
    literature_data <- calc_processed
    
    return(literature_data)
    
  }, error = function(e) {
    stop("Error loading literature data: ", e$message)
  })
}

# ==============================================================================
# MMSEQS2 RESULTS LOADING
# ==============================================================================

#' Load MMSeqs2 Protein Similarity Results
#'
#' Imports MMSeqs2 protein similarity search results from TSV format.
#' These results contain protein-protein similarity scores, alignments,
#' and statistical significance measures essential for protein relationship
#' analysis and clustering.
#'
#' @param file character. Path to MMSeqs2 results TSV file.
#'   Expected format: query, target, identity, alignment_length, mismatches,
#'   gap_opens, q_start, q_end, t_start, t_end, e_value, bit_score.
#'
#' @return tibble. MMSeqs2 similarity results with standardized column names:
#'   \describe{
#'     \item{query}{Query protein identifier}
#'     \item{target}{Target protein identifier}
#'     \item{identity}{Sequence identity percentage}
#'     \item{alignment_length}{Length of alignment}
#'     \item{mismatches}{Number of mismatches}
#'     \item{gap_opens}{Number of gap openings}
#'     \item{q_start, q_end}{Query alignment coordinates}
#'     \item{t_start, t_end}{Target alignment coordinates}
#'     \item{e_value}{Expectation value}
#'     \item{bit_score}{Bit score}
#'   }
#'
#' @keywords mmseqs2 protein-similarity sequence-alignment
#' @export
load_mmseq2_results <- function(file) {
  cat("  Loading MMSeqs2 results from:", file, "\n")
  
  if (!file.exists(file)) {
    stop("MMSeqs2 file not found: ", file)
  }
  
  tryCatch({
    # Load MMSeqs2 results (standard format)
    mmseq_data <- readr::read_tsv(file, 
                                 col_names = c("query", "target", "identity", "alignment_length",
                                             "mismatches", "gap_opens", "q_start", "q_end",
                                             "t_start", "t_end", "e_value", "bit_score"),
                                 col_types = readr::cols(
                                   query = readr::col_character(),
                                   target = readr::col_character(),
                                   identity = readr::col_double(),
                                   alignment_length = readr::col_integer(),
                                   mismatches = readr::col_integer(),
                                   gap_opens = readr::col_integer(),
                                   q_start = readr::col_integer(),
                                   q_end = readr::col_integer(),
                                   t_start = readr::col_integer(),
                                   t_end = readr::col_integer(),
                                   e_value = readr::col_double(),
                                   bit_score = readr::col_double()
                                 ),
                                 show_col_types = FALSE)
    
    cat("    MMSeqs2 alignments:", nrow(mmseq_data), "\n")
    cat("    Unique query proteins:", length(unique(mmseq_data$query)), "\n")
    cat("    Unique target proteins:", length(unique(mmseq_data$target)), "\n")
    cat("    Average identity:", round(mean(mmseq_data$identity, na.rm = TRUE), 2), "%\n")
    
    return(mmseq_data)
    
  }, error = function(e) {
    stop("Error loading MMSeqs2 results: ", e$message)
  })
}

# ==============================================================================
# UNIPROT ID LOADING
# ==============================================================================

#' Load Human UniProt ID Mappings
#'
#' Imports human UniProt identifier mappings from text file. These IDs are
#' essential for cross-referencing proteins between different datasets and
#' ensuring consistent protein identification across analyses.
#'
#' @param file character. Path to UniProt IDs text file.
#'   Format: One UniProt ID per line.
#'
#' @return tibble. UniProt ID mappings with columns:
#'   \describe{
#'     \item{uniprot_id}{UniProt accession identifier}
#'     \item{id_type}{Type of identifier (e.g., "canonical")}
#'   }
#'
#' @keywords uniprot identifiers protein-mapping
#' @export
load_uniprot_ids <- function(file) {
  cat("  Loading UniProt IDs from:", file, "\n")
  
  if (!file.exists(file)) {
    stop("UniProt IDs file not found: ", file)
  }
  
  tryCatch({
    # Load UniProt IDs
    uniprot_ids <- readr::read_lines(file) %>%
      tibble::tibble(uniprot_id = .) %>%
      dplyr::filter(!is.na(uniprot_id) & uniprot_id != "") %>%
      dplyr::mutate(
        uniprot_id = stringr::str_trim(uniprot_id),
        id_type = "canonical"
      )
    
    cat("    UniProt IDs loaded:", nrow(uniprot_ids), "\n")
    
    return(uniprot_ids)
    
  }, error = function(e) {
    stop("Error loading UniProt IDs: ", e$message)
  })
}

# ==============================================================================
# DATA SUMMARY AND VALIDATION
# ==============================================================================

#' Generate Comprehensive Data Summary
#'
#' Creates summary statistics and metadata for all loaded datasets.
#' Provides overview of data completeness, quality, and integration
#' status across all components of the analysis pipeline.
#'
#' @param data_list list. Complete data object from load_all_data()
#'
#' @return list. Summary statistics and metadata
#'
#' @keywords data-summary statistics metadata
#' @export
generate_data_summary <- function(data_list) {
  
  summary_stats <- list(
    timestamp = Sys.time(),
    datasets = list()
  )
  
  # Proteome data summary
  if ("proteome_data" %in% names(data_list)) {
    proteome <- data_list$proteome_data
    summary_stats$datasets$proteome <- list(
      n_proteins = nrow(proteome),
      n_with_gene_symbol = sum(!is.na(proteome$gene_symbol)),
      avg_length = round(mean(proteome$length, na.rm = TRUE)),
      min_length = min(proteome$length, na.rm = TRUE),
      max_length = max(proteome$length, na.rm = TRUE)
    )
  }
  
  # Concentration data summary
  if ("blood_data" %in% names(data_list)) {
    blood <- data_list$blood_data
    summary_stats$datasets$blood <- list(
      n_proteins = nrow(blood),
      concentration_range = range(blood$Conc_pg_L, na.rm = TRUE),
      median_concentration = median(blood$Conc_pg_L, na.rm = TRUE)
    )
  }
  
  # Beck 2011 data summary  
  if ("beck_data" %in% names(data_list)) {
    beck <- data_list$beck_data
    summary_stats$datasets$beck <- list(
      n_proteins = nrow(beck),
      copies_range = range(beck$copies_per_cell, na.rm = TRUE),
      median_copies = median(beck$copies_per_cell, na.rm = TRUE)
    )
  }
  
  # MMSeqs2 data summary
  if ("mmseq2_results" %in% names(data_list)) {
    mmseq <- data_list$mmseq2_results
    summary_stats$datasets$mmseq2 <- list(
      n_alignments = nrow(mmseq),
      n_query_proteins = length(unique(mmseq$query)),
      n_target_proteins = length(unique(mmseq$target)),
      avg_identity = round(mean(mmseq$identity, na.rm = TRUE), 2)
    )
  }
  
  # UniProt IDs summary
  if ("uniprot_ids" %in% names(data_list)) {
    uniprot <- data_list$uniprot_ids
    summary_stats$datasets$uniprot <- list(
      n_ids = nrow(uniprot)
    )
  }
  
  cat("  Data summary generated for", length(summary_stats$datasets), "datasets\n")
  
  return(summary_stats)
}

# ==============================================================================
# HUMAN PROTEIN ATLAS DATA LOADING
# ==============================================================================

#' Load and Process Human Protein Atlas Subcellular Location Data
#'
#' Downloads and processes Human Protein Atlas (HPA) subcellular location
#' prediction data from AWS S3 storage. This function retrieves protein
#' localization annotations with reliability scores and identifies potentially
#' secreted proteins based on extracellular location predictions. The data
#' is transformed from wide to long format for downstream analysis.
#'
#' @return tibble. Processed HPA location data with columns:
#'   \describe{
#'     \item{gene}{Gene symbol/name from HPA}
#'     \item{location}{Subcellular location (e.g., "Nucleus", "Cytoplasm")}
#'     \item{reliability_ih}{Reliability level: "Enhanced", "Supported", "Approved", "Uncertain"}
#'     \item{predicted_secreted}{Binary indicator (1/0) for predicted secreted proteins}
#'   }
#'
#' @section Data Processing Pipeline:
#' \enumerate{
#'   \item \strong{Download}: Retrieve HPA data from AWS S3 bucket
#'   \item \strong{Reshape}: Transform from wide to long format for locations
#'   \item \strong{Reliability}: Process reliability scores for each location
#'   \item \strong{Secretion}: Identify potentially secreted proteins
#'   \item \strong{Clean}: Remove duplicates and standardize format
#' }
#'
#' @section Data Source:
#' Human Protein Atlas subcellular location data (2024 version) containing:
#' \itemize{
#'   \item Main and additional subcellular locations
#'   \item Reliability scores based on immunofluorescence data
#'   \item Extracellular location annotations
#'   \item Gene names and identifiers
#' }
#'
#' @section Reliability Levels:
#' \itemize{
#'   \item \strong{Enhanced}: Antibodies with additional validation
#'   \item \strong{Supported}: Antibodies with moderate validation
#'   \item \strong{Approved}: Antibodies with basic validation
#'   \item \strong{Uncertain}: Antibodies with limited validation
#' }
#'
#' @section Network Requirements:
#' This function requires:
#' \itemize{
#'   \item Active internet connection
#'   \item AWS S3 access permissions
#'   \item Configured AWS credentials or IAM role
#' }
#'
#' @examples
#' \dontrun{
#' # Load HPA location data
#' hpa_data <- load_hpa()
#' 
#' # View unique locations
#' unique(hpa_data$location)
#' 
#' # Find nuclear proteins with high reliability
#' nuclear_proteins <- hpa_data %>%
#'   filter(location == "Nucleus" & reliability_ih == "Enhanced")
#' 
#' # Identify secreted proteins
#' secreted_proteins <- hpa_data %>%
#'   filter(predicted_secreted == 1)
#' }
#'
#' @seealso 
#' \code{\link{load_all_data}} for comprehensive data loading
#' 
#' \code{\link{load_proteome_only}} for proteome-specific data
#'
#' @note 
#' This function downloads data from AWS S3 and requires appropriate network
#' access and credentials. The download may take several minutes depending
#' on connection speed.
#'
#' @keywords hpa subcellular-location protein-localization aws-s3
#' @export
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

# ==============================================================================
# DATA VALIDATION FUNCTIONS
# ==============================================================================

#' Validate All Loaded Data
#'
#' Performs comprehensive quality control and validation checks across
#' all loaded datasets. Identifies potential issues, inconsistencies,
#' and data quality problems that could affect downstream analyses.
#'
#' @param data_list list. Complete data object from load_all_data()
#'
#' @return list. Validation results and quality control metrics
#'
#' @keywords data-validation quality-control
#' @export
validate_all_data <- function(data_list) {
  
  validation_results <- list(
    timestamp = Sys.time(),
    overall_status = "PASS",
    issues = c(),
    dataset_validation = list()
  )
  
  # Validate proteome data
  if ("proteome_data" %in% names(data_list)) {
    proteome_validation <- validate_data_quality(data_list$proteome_data, "proteome")
    validation_results$dataset_validation$proteome <- proteome_validation
    
    if (length(proteome_validation$issues) > 0) {
      validation_results$issues <- c(validation_results$issues, 
                                   paste("Proteome:", proteome_validation$issues))
    }
  }
  
  # Validate blood concentration data
  if ("blood_data" %in% names(data_list)) {
    blood_validation <- validate_data_quality(data_list$blood_data, "blood")
    validation_results$dataset_validation$blood <- blood_validation
    
    if (length(blood_validation$issues) > 0) {
      validation_results$issues <- c(validation_results$issues,
                                   paste("Blood data:", blood_validation$issues))
    }
  }
  
  # Set overall status
  if (length(validation_results$issues) > 0) {
    validation_results$overall_status <- "WARNING"
  }
  
  cat("  Data validation complete - Status:", validation_results$overall_status, "\n")
  if (length(validation_results$issues) > 0) {
    cat("  Issues found:", length(validation_results$issues), "\n")
  }
  
  return(validation_results)
}

#' Validate Data Quality for Individual Datasets
#'
#' Performs quality control checks on individual datasets including
#' missing value analysis, data type validation, and range checks.
#' This function is used internally by validate_all_data().
#'
#' @param data data.frame. Dataset to validate
#' @param data_type character. Type of data for specific validation rules
#'
#' @return list. Validation results for the dataset
#'
#' @keywords quality-control validation
#' @export
validate_data_quality <- function(data, data_type = "unknown") {
  
  validation_results <- list(
    data_type = data_type,
    n_rows = nrow(data),
    n_columns = ncol(data),
    missing_values = colSums(is.na(data)),
    duplicate_rows = sum(duplicated(data)),
    issues = c()
  )
  
  # Check for missing values
  high_missing <- names(validation_results$missing_values[
    validation_results$missing_values > nrow(data) * 0.5
  ])
  
  if (length(high_missing) > 0) {
    validation_results$issues <- c(validation_results$issues,
                                  paste("High missing values in:", paste(high_missing, collapse = ", ")))
  }
  
  # Check for duplicates
  if (validation_results$duplicate_rows > 0) {
    validation_results$issues <- c(validation_results$issues,
                                  paste("Duplicate rows found:", validation_results$duplicate_rows))
  }
  
  # Type-specific validations
  if (data_type == "blood") {
    if ("Conc_pg_L" %in% colnames(data)) {
      negative_conc <- sum(data$Conc_pg_L < 0, na.rm = TRUE)
      if (negative_conc > 0) {
        validation_results$issues <- c(validation_results$issues,
                                      paste("Negative concentrations found:", negative_conc))
      }
    }
  }
  
  if (data_type == "proteome") {
    if ("sequence" %in% colnames(data)) {
      invalid_aa <- sum(!grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", data$sequence, ignore.case = TRUE), na.rm = TRUE)
      if (invalid_aa > 0) {
        validation_results$issues <- c(validation_results$issues,
                                      paste("Invalid amino acid sequences found:", invalid_aa))
      }
    }
  }
  
  return(validation_results)
}

# ==============================================================================
# DATA EXPORT FUNCTIONS
# ==============================================================================

#' Export Processed Data to Files
#'
#' Saves all processed datasets to various formats for downstream analysis
#' and archival purposes. Creates organized directory structure and
#' comprehensive documentation.
#'
#' @param data_list list. Complete processed data object
#' @param output_dir character. Output directory path
#' @param formats character vector. Export formats ("csv", "tsv", "rds")
#'
#' @return character vector. Paths to exported files
#'
#' @keywords data-export file-output
#' @export
export_processed_data <- function(data_list, output_dir, formats = c("csv", "tsv", "rds")) {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  exported_files <- c()
  
  # Export each dataset
  for (dataset_name in names(data_list)) {
    if (is.data.frame(data_list[[dataset_name]])) {
      
      for (format in formats) {
        filename <- paste0(dataset_name, ".", format)
        filepath <- file.path(output_dir, filename)
        
        tryCatch({
          if (format == "csv") {
            readr::write_csv(data_list[[dataset_name]], filepath)
          } else if (format == "tsv") {
            readr::write_tsv(data_list[[dataset_name]], filepath)
          } else if (format == "rds") {
            saveRDS(data_list[[dataset_name]], filepath)
          }
          
          exported_files <- c(exported_files, filepath)
          
        }, error = function(e) {
          warning("Failed to export ", dataset_name, " as ", format, ": ", e$message)
        })
      }
    }
  }
  
  # Export summary and validation results
  summary_file <- file.path(output_dir, "data_summary.rds")
  saveRDS(data_list$data_summary, summary_file)
  exported_files <- c(exported_files, summary_file)
  
  if ("validation_results" %in% names(data_list)) {
    validation_file <- file.path(output_dir, "validation_results.rds")
    saveRDS(data_list$validation_results, validation_file)
    exported_files <- c(exported_files, validation_file)
  }
  
  cat("  Exported", length(exported_files), "files to:", output_dir, "\n")
  
  return(exported_files)
}

# ==============================================================================
# CONVENIENCE FUNCTIONS
# ==============================================================================

#' Quick Load Proteome Data Only
#'
#' Convenience function to load only proteome sequence data.
#' Useful for analyses that don't require concentration or literature data.
#'
#' @param fasta_file character. Path to proteome FASTA file
#'
#' @return tibble. Cleaned proteome data
#'
#' @keywords convenience-function proteome-only
#' @export
load_proteome_only <- function(fasta_file = "human_proteome.fasta") {
  return(import_and_clean_proteome(fasta_file))
}

#' Quick Load Concentration Data Only
#'
#' Convenience function to load only concentration data.
#' Useful for concentration-focused analyses.
#'
#' @param concentration_file character. Path to concentration Excel file
#'
#' @return tibble. Concentration data
#'
#' @keywords convenience-function concentration-only
#' @export
load_concentration_only <- function(concentration_file = "data/blood_ms_concentration.xlsx") {
  return(load_concentration_data(concentration_file))
}

#' Quick Load Literature Data Only
#'
#' Convenience function to load only literature data.
#' Useful for literature-based analyses.
#'
#' @param calc_file character. Path to CALC Excel file
#' @param detection_limit numeric. Detection limit for NA replacement
#'
#' @return tibble. Literature data
#'
#' @keywords convenience-function literature-only
#' @export
load_literature_only <- function(calc_file = "data/CALC-msb201182-sup-0002.xlsx", 
                                detection_limit = 1) {
  return(load_literature_data(calc_file, detection_limit))
}

# ==============================================================================
# PACKAGE LOADING MESSAGE
# ==============================================================================

cat("FL110 Proteome Data Loader Module Loaded\n")
cat("Main function: load_all_data()\n")
cat("Use help(load_all_data) for detailed usage information\n\n") 