#!/usr/bin/env Rscript

# Test script for fluorosequencing simulation
cat("Testing fluorosequencing simulation...\n")

# Load required libraries
suppressPackageStartupMessages({
  library(Biostrings)
  library(ggplot2)
  library(dplyr)
  library(R6)
})

# Source the simulation functions (but not the main execution)
source("code/07_fluorosequencing_simulation.R")

# Create a small test proteome
test_proteome <- AAStringSet(c(
  "PROT1" = "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
  "PROT2" = "MVKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
  "PROT3" = "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
  "PROT4" = "MKLRYVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
  "PROT5" = "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGCR"
))

cat("Test proteome created with", length(test_proteome), "proteins\n")

# Test the simulation with minimal parameters
cat("Running simulation with minimal parameters...\n")

results <- simulate_fluorosequencing(
  proteome = test_proteome,
  cleave = "K",
  labels = c("K" = "red", "R" = "green", "Y" = "blue"),
  attachment = "C",
  label_failure_prob = 0.1,
  edman_success_prob = 0.95,
  photobleaching_constant = 0.05,
  cycles = 20,
  simulation_depth = 10,
  min_observations = 2,
  min_specificity = 0.8,
  parallel_cores = 1,
  verbose = TRUE
)

# Display results
cat("\n=== TEST RESULTS ===\n")
cat("Total proteins:", results$total_proteins, "\n")
cat("Identified proteins:", length(results$identified_proteins), "\n")
cat("Identification rate:", round(results$identification_rate * 100, 1), "%\n")
cat("Trie nodes:", results$trie_stats$total_nodes, "\n")

if (length(results$identified_proteins) > 0) {
  cat("Identified protein IDs:", paste(results$identified_proteins, collapse = ", "), "\n")
}

# Test individual functions
cat("\n=== TESTING INDIVIDUAL FUNCTIONS ===\n")

# Test proteolysis
test_seq <- "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC"
peptides <- proteolyze_protein(test_seq, "K")
cat("Proteolysis test: Generated", length(peptides), "peptides\n")

# Test trie functionality
trie <- FluoroTrie$new()
test_sequence <- list(
  list(amino_acid = "K", position = 1),
  list(amino_acid = "R", position = 5),
  list(amino_acid = "Y", position = 10)
)
trie$insert_sequence(test_sequence, "TEST_PROTEIN")
cat("Trie test: Inserted sequence successfully\n")

# Test visualization (without saving)
cat("Testing visualization...\n")
plots <- visualize_simulation_results(results, save_plots = FALSE)
cat("Visualization test: Generated", length(plots), "plots\n")

cat("\n=== ALL TESTS COMPLETED SUCCESSFULLY ===\n") 