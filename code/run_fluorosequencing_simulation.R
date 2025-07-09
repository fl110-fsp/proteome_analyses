#!/usr/bin/env Rscript

#' Integration Script for Fluorosequencing Simulation
#'
#' @description
#' This script demonstrates how to integrate the fluorosequencing simulation
#' with your existing proteome analysis pipeline.
#'
#' @author Diogo M. Camacho

# Load the simulation functions
source("code/07_fluorosequencing_simulation.R")

# Load existing pipeline functions if needed
if (file.exists("code/00_data_loader.R")) {
  source("code/00_data_loader.R")
}

#' Run Fluorosequencing Analysis
#'
#' @description
#' Main function to run fluorosequencing simulation with your proteome data
#'
#' @param proteome_file Path to proteome FASTA file
#' @param output_prefix Prefix for output files
#' @param experimental_params List of experimental parameters
#' @return List of simulation results
run_fluorosequencing_analysis <- function(
  proteome_file = "human_proteome.fasta",
  output_prefix = "fluorosequencing",
  experimental_params = NULL
) {
  
  cat("Loading proteome data...\n")
  
  # Load proteome
  if (file.exists(proteome_file)) {
    proteome <- readAAStringSet(proteome_file)
  } else {
    stop("Proteome file not found: ", proteome_file)
  }
  
  # Default experimental parameters
  if (is.null(experimental_params)) {
    experimental_params <- list(
      cleave = "K",                    # Trypsin-like cleavage
      labels = c("K" = "red", "R" = "green", "Y" = "blue"),
      attachment = "C",                # Cysteine attachment
      label_failure_prob = 0.15,       # 15% labeling failure
      edman_success_prob = 0.92,       # 92% Edman success
      photobleaching_constant = 0.08,  # Photobleaching rate
      cycles = 60,                     # Number of cycles
      simulation_depth = 200,          # Simulations per protein
      min_observations = 15,           # Min observations for ID
      min_specificity = 0.85,          # Min specificity for ID
      parallel_cores = 4               # Parallel processing
    )
  }
  
  cat("Running fluorosequencing simulation...\n")
  
  # Run simulation
  results <- do.call(simulate_fluorosequencing, 
                     c(list(proteome = proteome), experimental_params))
  
  # Generate outputs
  cat("Generating outputs...\n")
  
  # Create output directories
  dir.create("results", showWarnings = FALSE)
  dir.create("figures", showWarnings = FALSE)
  
  # Save results
  saveRDS(results, paste0("results/", output_prefix, "_results.rds"))
  
  # Generate visualizations
  plots <- visualize_simulation_results(results)
  
  # Generate report
  generate_simulation_report(results, 
                             paste0("results/", output_prefix, "_report.txt"))
  
  # Print summary
  cat("\n=== FLUOROSEQUENCING SIMULATION SUMMARY ===\n")
  cat("Total proteins:", results$total_proteins, "\n")
  cat("Identified proteins:", length(results$identified_proteins), "\n")
  cat("Identification rate:", round(results$identification_rate * 100, 1), "%\n")
  cat("Trie nodes:", results$trie_stats$total_nodes, "\n")
  cat("Unique fluorosequences:", results$trie_stats$total_sequences, "\n")
  
  return(results)
}

#' Parameter Sensitivity Analysis
#'
#' @description
#' Analyze how different experimental parameters affect protein identification
#'
#' @param proteome Proteome to analyze
#' @param parameter_grid List of parameter combinations to test
#' @return Data frame with sensitivity analysis results
parameter_sensitivity_analysis <- function(proteome, parameter_grid) {
  
  results_df <- data.frame()
  
  for (i in 1:nrow(parameter_grid)) {
    cat("Testing parameter set", i, "of", nrow(parameter_grid), "\n")
    
    params <- as.list(parameter_grid[i, ])
    
    # Run simulation
    sim_results <- do.call(simulate_fluorosequencing, 
                          c(list(proteome = proteome), params))
    
    # Extract key metrics
    results_df <- rbind(results_df, data.frame(
      parameter_set = i,
      identification_rate = sim_results$identification_rate,
      identified_proteins = length(sim_results$identified_proteins),
      total_proteins = sim_results$total_proteins,
      label_failure_prob = params$label_failure_prob,
      edman_success_prob = params$edman_success_prob,
      photobleaching_constant = params$photobleaching_constant
    ))
  }
  
  return(results_df)
}

# Example usage
if (!interactive()) {
  # Run with default parameters
  results <- run_fluorosequencing_analysis()
  
  # Optionally run parameter sensitivity analysis
  if (FALSE) {  # Change to TRUE to run sensitivity analysis
    parameter_grid <- expand.grid(
      label_failure_prob = c(0.05, 0.1, 0.15, 0.2),
      edman_success_prob = c(0.9, 0.92, 0.95, 0.98),
      photobleaching_constant = c(0.05, 0.08, 0.1, 0.12)
    )
    
    sensitivity_results <- parameter_sensitivity_analysis(proteome, parameter_grid)
    write.csv(sensitivity_results, "results/parameter_sensitivity.csv", row.names = FALSE)
  }
} 