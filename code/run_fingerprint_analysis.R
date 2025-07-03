# ==============================================================================
# RUN AMINO ACID FINGERPRINT ANALYSIS
# ==============================================================================
# 
# This script runs the comprehensive amino acid modification analysis
# to determine optimal strategies for creating unique protein fingerprints
# in nanopore proteomics applications.
#
# Updated with literature-based chemical feasibility scoring system and
# realistic modification simulation based on:
#   - Fischer, N.H., et al. (2023). Biomaterials Science, 11(3), 719-748.
#   - Koniev, O. & Wagner, A. (2015). Chemical Society Reviews, 44, 5495-5551.
#   - Kalkhof, S. & Sinz, A. (2008). Analytical and Bioanalytical Chemistry, 392, 305-312.

# Load required libraries and functions
source("amino_acid_fingerprint_analysis.R")
source("00_data_loader.R")  # For loading proteome data
library(dplyr)

# ==============================================================================
# MAIN EXECUTION
# ==============================================================================

main <- function(realistic_simulation = TRUE, n_simulation_runs = 100) {
  cat("=== NANOPORE PROTEOMICS FINGERPRINT OPTIMIZATION ===\n")
  cat("=== WITH REALISTIC MODIFICATION SIMULATION ===\n\n")
  
  # Load proteome data
  cat("Loading human proteome data...\n")
  proteome_data <- load_proteome_data()
  
  if (is.null(proteome_data) || nrow(proteome_data) == 0) {
    cat("Error: Could not load proteome data. Checking for existing data files...\n")
    
    # Try to load from existing RData file
    if (file.exists("data/proteome_data.RData")) {
      cat("Loading from proteome_data.RData...\n")
      load("data/proteome_data.RData")
      
      # Check what objects were loaded
      if (exists("proteome_analysis_results")) {
        proteome_data <- proteome_analysis_results$proteome_with_properties
      } else if (exists("proteome_df")) {
        proteome_data <- proteome_df
      } else {
        cat("Available objects:", ls(), "\n")
        stop("Could not find suitable proteome data in loaded file")
      }
    } else {
      # Try to create minimal dataset from FASTA file
      cat("Attempting to load from FASTA file...\n")
      proteome_data <- load_fasta_data()
    }
  }
  
  # Verify data structure
  cat("Proteome data loaded successfully!\n")
  cat("  Proteins:", nrow(proteome_data), "\n")
  cat("  Columns:", paste(names(proteome_data), collapse = ", "), "\n\n")
  
  # Ensure we have the required 'sequence' column
  if (!"sequence" %in% names(proteome_data)) {
    stop("Error: 'sequence' column not found in proteome data")
  }
  
  # For demonstration, use a subset if dataset is very large
  if (nrow(proteome_data) > 3000) {
    cat("Using subset of", 3000, "proteins for analysis (realistic simulation is computationally intensive)...\n")
    set.seed(123)  # For reproducibility
    proteome_subset <- proteome_data[sample(nrow(proteome_data), 3000), ]
  } else {
    proteome_subset <- proteome_data
  }
  
  # Run the comprehensive fingerprint analysis with realistic simulation
  cat("\nStarting amino acid fingerprint analysis...\n")
  if (realistic_simulation) {
    cat("REALISTIC SIMULATION ENABLED:\n")
    cat("  - Literature-based modification efficiency rates\n")
    cat("  - Amino acid accessibility factors\n")
    cat("  - Cross-reactivity effects\n")
    cat("  - Stochastic simulation runs:", n_simulation_runs, "\n\n")
  }
  
  fingerprint_results <- analyze_aa_modification_strategy(
    proteome_df = proteome_subset,
    target_uniqueness = 0.99,
    max_modifications = 8,
    include_chemical_assessment = TRUE,
    realistic_simulation = realistic_simulation,
    n_simulation_runs = n_simulation_runs
  )
  
  # Save results
  cat("\nSaving results...\n")
  
  # Create results directory if it doesn't exist
  if (!dir.exists("results")) {
    dir.create("results", recursive = TRUE)
  }
  
  # Save the complete results
  save(fingerprint_results, file = "results/fingerprint_analysis_results_realistic.RData")
  
  # Save summary tables
  write.csv(fingerprint_results$amino_acid_rankings, 
            "results/amino_acid_rankings_realistic.csv", row.names = FALSE)
  
  write.csv(fingerprint_results$uniqueness_results, 
            "results/uniqueness_analysis_realistic.csv", row.names = FALSE)
  
  if (!is.null(fingerprint_results$chemical_assessment)) {
    write.csv(fingerprint_results$chemical_assessment, 
              "results/chemical_feasibility_assessment_realistic.csv", row.names = FALSE)
  }
  
  # Save visualizations
  cat("Saving visualizations...\n")
  
  if (!dir.exists("figures")) {
    dir.create("figures", recursive = TRUE)
  }
  
  # Save plots
  tryCatch({
    ggsave("figures/amino_acid_frequencies_realistic.png", 
           fingerprint_results$visualizations$aa_frequencies,
           width = 12, height = 8, dpi = 300)
    
    ggsave("figures/uniqueness_by_modifications_realistic.png", 
           fingerprint_results$visualizations$uniqueness_by_modifications,
           width = 12, height = 8, dpi = 300)
    
    ggsave("figures/amino_acid_rankings_realistic.png", 
           fingerprint_results$visualizations$aa_rankings,
           width = 12, height = 8, dpi = 300)
    
    if (!is.null(fingerprint_results$visualizations$chemical_feasibility)) {
      ggsave("figures/chemical_feasibility_realistic.png", 
             fingerprint_results$visualizations$chemical_feasibility,
             width = 12, height = 8, dpi = 300)
    }
    
    ggsave("figures/minimum_modifications_realistic.png", 
           fingerprint_results$visualizations$minimum_modifications,
           width = 12, height = 8, dpi = 300)
    
    # Save realistic simulation specific plots
    if (realistic_simulation) {
      if (!is.null(fingerprint_results$visualizations$modification_efficiency)) {
        ggsave("figures/modification_efficiency_parameters.png", 
               fingerprint_results$visualizations$modification_efficiency,
               width = 12, height = 8, dpi = 300)
      }
      
      if (!is.null(fingerprint_results$visualizations$uncertainty_analysis)) {
        ggsave("figures/uncertainty_analysis.png", 
               fingerprint_results$visualizations$uncertainty_analysis,
               width = 12, height = 8, dpi = 300)
      }
    }
    
    cat("Visualizations saved successfully!\n")
  }, error = function(e) {
    cat("Warning: Some visualizations could not be saved:", e$message, "\n")
  })
  
  # Generate detailed report
  generate_detailed_report(fingerprint_results, realistic_simulation)
  
  cat("\n=== ANALYSIS COMPLETE ===\n")
  cat("Results saved to 'results/' directory\n")
  cat("Figures saved to 'figures/' directory\n")
  cat("Detailed report saved as 'results/fingerprint_analysis_report_realistic.txt'\n\n")
  
  return(fingerprint_results)
}

# ==============================================================================
# DATA LOADING FUNCTIONS
# ==============================================================================

#' Load proteome data from available sources
#' @return Proteome data frame
load_proteome_data <- function() {
  
  # Try to load from existing analysis results first
  if (file.exists("../data/proteome_data.RData")) {
    cat("Loading from proteome_data.RData...\n")
    load("../data/proteome_data.RData")
    
    # Check for various possible object names
    if (exists("proteome_analysis_results")) {
      return(proteome_analysis_results$proteome_with_properties)
    } else if (exists("proteome_df")) {
      return(proteome_df)
    } else if (exists("df_proteome")) {
      return(df_proteome)
    } else {
      cat("Available objects:", ls(), "\n")
      stop("Could not find suitable proteome data in loaded file")
    }
  }
  
  # Try to load from FASTA file
  return(load_fasta_data())
}

#' Load data from FASTA file
#' @return Proteome data frame
load_fasta_data <- function() {
  
  fasta_file <- "human_proteome.fasta"
  if (!file.exists(fasta_file)) {
    cat("FASTA file not found at:", fasta_file, "\n")
    return(NULL)
  }
  
  cat("Loading sequences from FASTA file...\n")
  
  # Read FASTA file - use a more memory-efficient approach for large files
  # First, count the number of sequences
  lines <- readLines(fasta_file, n = 1000)  # Read first 1000 lines to estimate
  header_count_sample <- sum(grepl("^>", lines))
  
  # For large files, sample a subset
  if (header_count_sample > 50) {
    cat("Large FASTA file detected, using sampling approach...\n")
    
    # Read all lines (this might take a moment for large files)
    all_lines <- readLines(fasta_file)
    header_indices <- which(grepl("^>", all_lines))
    n_proteins <- length(header_indices)
    
    cat("Found", n_proteins, "protein sequences in FASTA\n")
    
    # For analysis purposes, sample a manageable subset
    if (n_proteins > 2000) {
      cat("Sampling 2000 proteins for analysis...\n")
      set.seed(123)
      sample_indices <- sort(sample(seq_along(header_indices), 2000))
      selected_headers <- header_indices[sample_indices]
    } else {
      selected_headers <- header_indices
    }
    
    # Extract sequences for selected headers
    proteome_data <- data.frame(
      protein_id = character(length(selected_headers)),
      sequence = character(length(selected_headers)),
      stringsAsFactors = FALSE
    )
    
    for (i in seq_along(selected_headers)) {
      if (i %% 100 == 0) cat("Processing protein", i, "of", length(selected_headers), "\n")
      
      header_idx <- selected_headers[i]
      
      # Extract header
      header <- all_lines[header_idx]
      proteome_data$protein_id[i] <- gsub("^>", "", header)
      
      # Extract sequence
      start_line <- header_idx + 1
      end_line <- ifelse(i < length(selected_headers), 
                        selected_headers[i + 1] - 1, 
                        length(all_lines))
      
      sequence_lines <- all_lines[start_line:end_line]
      sequence_lines <- sequence_lines[!grepl("^>", sequence_lines)]
      proteome_data$sequence[i] <- paste(sequence_lines, collapse = "")
    }
    
  } else {
    # Handle smaller files normally
    lines <- readLines(fasta_file)
    header_lines <- grep("^>", lines)
    n_proteins <- length(header_lines)
    
    cat("Found", n_proteins, "protein sequences\n")
    
    proteome_data <- data.frame(
      protein_id = character(n_proteins),
      sequence = character(n_proteins),
      stringsAsFactors = FALSE
    )
    
    for (i in 1:n_proteins) {
      # Extract header
      header <- lines[header_lines[i]]
      proteome_data$protein_id[i] <- gsub("^>", "", header)
      
      # Extract sequence
      start_line <- header_lines[i] + 1
      end_line <- ifelse(i < n_proteins, header_lines[i + 1] - 1, length(lines))
      
      sequence_lines <- lines[start_line:end_line]
      sequence_lines <- sequence_lines[!grepl("^>", sequence_lines)]
      proteome_data$sequence[i] <- paste(sequence_lines, collapse = "")
    }
  }
  
  # Clean sequences (remove any non-amino acid characters)
  proteome_data$sequence <- gsub("[^ARNDCEQGHILKMFPSTWYV]", "", proteome_data$sequence)
  
  # Remove empty sequences
  proteome_data <- proteome_data[nchar(proteome_data$sequence) > 0, ]
  
  cat("Loaded", nrow(proteome_data), "valid protein sequences\n")
  
  return(proteome_data)
}

# ==============================================================================
# REPORTING FUNCTIONS
# ==============================================================================

#' Generate detailed analysis report
#' @param results Fingerprint analysis results
#' @param realistic_simulation Whether realistic simulation was used
generate_detailed_report <- function(results, realistic_simulation = FALSE) {
  
  report_file <- "results/fingerprint_analysis_report_realistic.txt"
  
  cat("Generating detailed report...\n")
  
  # Open file connection
  report_conn <- file(report_file, "w")
  
  # Write report header
  header_lines <- c(
    "===============================================================================",
    "AMINO ACID FINGERPRINT ANALYSIS - DETAILED REPORT",
    if (realistic_simulation) "WITH REALISTIC MODIFICATION SIMULATION" else "",
    "===============================================================================",
    "",
    paste("Generated on:", Sys.time()),
    paste("Analysis parameters:"),
    paste("  - Proteins analyzed:", results$parameters$n_proteins),
    paste("  - Target uniqueness:", results$parameters$target_uniqueness * 100, "%"),
    paste("  - Maximum modifications tested:", results$parameters$max_modifications)
  )
  
  if (realistic_simulation) {
    header_lines <- c(header_lines,
      "",
      "REALISTIC SIMULATION ENABLED:",
      "  - Literature-based modification efficiency rates",
      "  - Amino acid accessibility factors", 
      "  - Cross-reactivity effects",
      paste("  - Stochastic simulation runs:", results$parameters$n_simulation_runs)
    )
  }
  
  header_lines <- c(header_lines, "")
  
  writeLines(header_lines, report_conn)
  
  # Executive summary
  min_mods <- results$recommendations$minimum_modifications
  writeLines(c(
    "EXECUTIVE SUMMARY",
    "================",
    ""
  ), report_conn)
  
  if (min_mods$achieves_target) {
    writeLines(c(
      paste("✓ TARGET ACHIEVED: Minimum", min_mods$minimum_needed, "amino acid modifications needed"),
      paste("✓ Best combination:", min_mods$best_available$best_combination),
      paste("✓ Achieves", sprintf("%.1f%%", min_mods$best_available$best_uniqueness * 100), "uniqueness"),
      ""
    ), report_conn)
  } else {
    writeLines(c(
      "✗ TARGET NOT ACHIEVED with tested modifications",
      paste("✓ Best achieved:", sprintf("%.1f%%", min_mods$best_available$best_uniqueness * 100), "uniqueness"),
      paste("✓ With", min_mods$best_available$n_modifications, "modifications:", min_mods$best_available$best_combination),
      ""
    ), report_conn)
  }
  
  # Top amino acids for modification
  writeLines(c(
    "TOP 10 AMINO ACIDS FOR MODIFICATION",
    "===================================",
    ""
  ), report_conn)
  
  top_10 <- head(results$amino_acid_rankings, 10)
  for (i in 1:nrow(top_10)) {
    aa_info <- top_10[i, ]
    writeLines(sprintf(
      "%2d. %s - Score: %.3f, Frequency: %.3f, Feasibility: %d/5",
      i, aa_info$amino_acid, aa_info$combined_score, 
      aa_info$mean_freq, aa_info$modification_feasibility
    ), report_conn)
  }
  
  writeLines("", report_conn)
  
  # Chemical modification strategies
  if (!is.null(results$chemical_assessment)) {
    writeLines(c(
      "CHEMICAL MODIFICATION STRATEGIES (LITERATURE-BASED)",
      "==================================================",
      "",
      "Feasibility scoring based on peer-reviewed literature:",
      "• Tier 1 (5/5): Lysine, Cysteine - most reliable bioconjugation targets",
      "• Tier 2 (4/5): Arginine, Asp, Glu, His - well-established chemistry", 
      "• Tier 3 (3/5): Tyr, Trp, Met, Ser, Thr - moderate feasibility",
      "• Tier 4 (2/5): Asn, Gln, Phe - limited specific chemistry",
      "• Tier 5 (1/5): Ala, Gly, Ile, Leu, Pro, Val - minimal modification options",
      "",
      "TOP MODIFICATION STRATEGIES:"
    ), report_conn)
    
    chem_top_5 <- head(results$recommendations$chemical_priorities, 5)
    for (i in 1:nrow(chem_top_5)) {
      aa_info <- chem_top_5[i, ]
      writeLines(sprintf(
        "%s: %s",
        aa_info$amino_acid, aa_info$modification_strategy
      ), report_conn)
      writeLines(sprintf(
        "    Feasibility: %d/5, Selectivity: %d/5, Reference: %s",
        aa_info$chemical_feasibility, aa_info$chemical_selectivity, 
        aa_info$literature_reference
      ), report_conn)
      writeLines("", report_conn)
    }
  }
  
  # Uniqueness progression
  writeLines(c(
    "UNIQUENESS PROGRESSION",
    "=====================",
    ""
  ), report_conn)
  
  progression <- min_mods$progression
  for (i in 1:nrow(progression)) {
    writeLines(sprintf(
      "%d modifications: %.1f%% uniqueness (combination: %s)",
      progression$n_modifications[i],
      progression$best_uniqueness[i] * 100,
      progression$best_combination[i]
    ), report_conn)
  }
  
  writeLines(c(
    "",
    "RECOMMENDATIONS",
    "==============",
    ""
  ), report_conn)
  
  # Generate specific recommendations
  if (min_mods$achieves_target) {
    writeLines(c(
      "RECOMMENDED APPROACH:",
      paste("1. Modify", min_mods$minimum_needed, "amino acids:", min_mods$best_available$best_combination),
      "2. This achieves the target 99% protein uniqueness",
      "3. Focus on high-feasibility modifications for practical implementation",
      ""
    ), report_conn)
  } else {
    writeLines(c(
      "RECOMMENDED APPROACH:",
      "1. Consider increasing the number of modifications beyond tested range",
      paste("2. Current best:", min_mods$best_available$n_modifications, "modifications achieve", 
            sprintf("%.1f%%", min_mods$best_available$best_uniqueness * 100), "uniqueness"),
      "3. Focus on amino acids with highest discriminatory power",
      ""
    ), report_conn)
  }
  
  # Technical considerations
  writeLines(c(
    "TECHNICAL CONSIDERATIONS",
    "=======================",
    "",
    "Literature-Based Chemical Modification Priorities:",
    "• Lysine (K) and Cysteine (C): Highest feasibility (5/5)",
    "  - Lysine: NHS esters, isothiocyanates (Kalkhof & Sinz, 2008)",
    "  - Cysteine: Maleimides, iodoacetamides (Koniev & Wagner, 2015)",
    "• Arginine (R), Aspartic acid (D), Glutamic acid (E): High feasibility (4/5)",
    "  - Well-established EDC/NHS coupling chemistry (Fischer et al., 2023)",
    "• Consider selectivity and potential side reactions",
    "",
    "Key Literature References:",
    "1. Fischer, N.H., et al. (2023). 'Chemical modification of proteins - challenges",
    "   and trends at the start of the 2020s'. Biomaterials Science, 11(3), 719-748.",
    "2. Koniev, O. & Wagner, A. (2015). 'Developments and recent advancements in the",
    "   field of endogenous amino acid selective bond forming reactions for bioconjugation'.",
    "   Chemical Society Reviews, 44, 5495-5551.",
    "3. Kalkhof, S. & Sinz, A. (2008). 'Chances and pitfalls of chemical cross-linking", 
    "   with amine-reactive N-hydroxysuccinimide esters'. Analytical and Bioanalytical",
    "   Chemistry, 392, 305-312.",
    "",
    "Nanopore Considerations:",
    "- Modified amino acids should create distinct electrical signatures",
    "- Avoid modifications that severely disrupt protein structure",
    "- Consider impact on protein translocation dynamics",
    "",
    "Implementation Strategy:",
    "1. Start with highest feasibility amino acids (K, C)",
    "2. Validate fingerprint uniqueness experimentally", 
    "3. Optimize modification conditions for consistency",
    "4. Develop automated analysis pipeline for fingerprint matching",
    ""
  ), report_conn)
  
  writeLines(c(
    "===============================================================================",
    "END OF REPORT",
    "==============================================================================="
  ), report_conn)
  
  close(report_conn)
  
  cat("Detailed report saved to:", report_file, "\n")
}

# ==============================================================================
# RUN ANALYSIS
# ==============================================================================

if (!interactive()) {
  # Run analysis when script is executed directly
  results <- main()
} 