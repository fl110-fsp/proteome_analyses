#!/usr/bin/env Rscript

#' Fluorosequencing Simulation Algorithm
#'
#' @description
#' This script implements the Monte Carlo simulation algorithm for protein fluorosequencing
#' as described in Supplement 1. The algorithm simulates proteolysis, amino acid labeling,
#' Edman degradation cycles, and photobleaching effects to predict protein identification
#' performance.
#'
#' @details
#' The simulation includes:
#' - Proteolysis at specific cleavage sites
#' - Peptide attachment via specific amino acids
#' - Fluorescent labeling with failure probability
#' - Edman degradation with success probability
#' - Photobleaching following exponential decay
#' - Prefix trie for efficient sequence storage
#' - Protein identification based on unique fluorosequences
#'
#' @author Diogo M. Camacho
#' @version 1.0
#' @date 2024

# Load required libraries
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(Biostrings)
  library(parallel)
  library(ggplot2)
  library(viridis)
  library(R6)
})

#' Prefix Trie Implementation for Fluorosequence Storage
#'
#' @description
#' R6 class implementing a prefix trie for efficient storage and retrieval
#' of fluorosequence patterns with protein counters.
#'
#' @field root The root node of the trie
#' @field total_nodes Total number of nodes in the trie
TrieNode <- R6Class("TrieNode",
  public = list(
    #' @field amino_acid The amino acid at this position
    amino_acid = NULL,
    #' @field position The position in the fluorosequence
    position = NULL,
    #' @field children List of child nodes
    children = NULL,
    #' @field protein_counters Map of protein -> count
    protein_counters = NULL,
    #' @field is_terminal Whether this is a terminal node
    is_terminal = FALSE,
    
    #' Initialize a new trie node
    #'
    #' @param amino_acid Character representing the amino acid
    #' @param position Integer position in sequence
    initialize = function(amino_acid = NULL, position = NULL) {
      self$amino_acid <- amino_acid
      self$position <- position
      self$children <- list()
      self$protein_counters <- list()
      self$is_terminal <- FALSE
    },
    
    #' Add a child node
    #'
    #' @param key String key for the child (amino_acid_position)
    #' @param node TrieNode object
    add_child = function(key, node) {
      self$children[[key]] <- node
    },
    
    #' Get a child node
    #'
    #' @param key String key for the child
    #' @return TrieNode object or NULL
    get_child = function(key) {
      return(self$children[[key]])
    },
    
    #' Increment protein counter
    #'
    #' @param protein_id String identifier for the protein
    increment_counter = function(protein_id) {
      if (is.null(self$protein_counters[[protein_id]])) {
        self$protein_counters[[protein_id]] <- 0
      }
      self$protein_counters[[protein_id]] <- self$protein_counters[[protein_id]] + 1
    },
    
    #' Get protein counter
    #'
    #' @param protein_id String identifier for the protein
    #' @return Integer count
    get_counter = function(protein_id) {
      counter <- self$protein_counters[[protein_id]]
      return(if (is.null(counter)) 0 else counter)
    }
  )
)

#' Fluorosequencing Trie Implementation
#'
#' @description
#' Complete trie implementation for storing fluorosequence patterns
FluoroTrie <- R6Class("FluoroTrie",
  public = list(
    #' @field root Root node of the trie
    root = NULL,
    #' @field total_nodes Total number of nodes
    total_nodes = 0,
    
    #' Initialize the trie
    initialize = function() {
      self$root <- TrieNode$new()
      self$total_nodes <- 1
    },
    
    #' Insert a fluorosequence into the trie
    #'
    #' @param sequence List of tuples (amino_acid, position)
    #' @param protein_id String identifier for the protein
    insert_sequence = function(sequence, protein_id) {
      current_node <- self$root
      
      for (i in seq_along(sequence)) {
        tuple <- sequence[[i]]
        key <- paste(tuple$amino_acid, tuple$position, sep = "_")
        
        if (is.null(current_node$get_child(key))) {
          new_node <- TrieNode$new(tuple$amino_acid, tuple$position)
          current_node$add_child(key, new_node)
          self$total_nodes <- self$total_nodes + 1
        }
        
        current_node <- current_node$get_child(key)
      }
      
      current_node$increment_counter(protein_id)
      current_node$is_terminal <- TRUE
    },
    
    #' Recursively traverse all nodes
    #'
    #' @param node Starting node (default: root)
    #' @return List of all nodes
    recursive_traverse = function(node = NULL) {
      if (is.null(node)) node <- self$root
      
      node_list <- list(node)
      
      for (child in node$children) {
        node_list <- c(node_list, self$recursive_traverse(child))
      }
      
      return(node_list)
    }
  )
)

#' Simulate Fluorosequencing Experiment
#'
#' @description
#' Main simulation function implementing the algorithm from Supplement 1
#'
#' @param proteome List of protein sequences (AAStringSet or character vector)
#' @param cleave Character indicating cleavage amino acid (default: "K")
#' @param labels Named vector of amino acid labels (default: c("K" = "red", "R" = "green"))
#' @param attachment Character indicating attachment amino acid (default: "C")
#' @param label_failure_prob Probability of label failure (default: 0.1)
#' @param edman_success_prob Probability of Edman success (default: 0.95)
#' @param photobleaching_constant Photobleaching constant (default: 0.1)
#' @param cycles Number of experimental cycles (default: 50)
#' @param simulation_depth Number of simulations per protein (default: 100)
#' @param min_observations Minimum observations for protein ID (default: 10)
#' @param min_specificity Minimum specificity for protein ID (default: 0.9)
#' @param parallel_cores Number of cores for parallel processing (default: 4)
#' @param verbose Logical indicating whether to print progress (default: TRUE)
#'
#' @return List containing simulation results and statistics
simulate_fluorosequencing <- function(
  proteome,
  cleave = "K",
  labels = c("K" = "red", "R" = "green", "Y" = "blue"),
  attachment = "C",
  label_failure_prob = 0.1,
  edman_success_prob = 0.95,
  photobleaching_constant = 0.1,
  cycles = 50,
  simulation_depth = 100,
  min_observations = 10,
  min_specificity = 0.9,
  parallel_cores = 4,
  verbose = TRUE
) {
  
  if (verbose) cat("Initializing fluorosequencing simulation...\n")
  
  # Input validation
  stopifnot(
    "proteome must be provided" = !missing(proteome),
    "label_failure_prob must be between 0 and 1" = label_failure_prob >= 0 & label_failure_prob <= 1,
    "edman_success_prob must be between 0 and 1" = edman_success_prob >= 0 & edman_success_prob <= 1,
    "photobleaching_constant must be non-negative" = photobleaching_constant >= 0,
    "cycles must be positive" = cycles > 0,
    "simulation_depth must be positive" = simulation_depth > 0,
    "min_observations must be positive" = min_observations > 0,
    "min_specificity must be between 0 and 1" = min_specificity >= 0 & min_specificity <= 1
  )
  
  # Convert proteome to character if necessary
  if (is(proteome, "AAStringSet")) {
    protein_names <- names(proteome)
    proteome <- as.character(proteome)
    names(proteome) <- protein_names
  }
  
  # Initialize trie for storing results
  trie <- FluoroTrie$new()
  
  # Initialize peptides storage
  peptides_by_protein <- list()
  
  if (verbose) cat("Performing proteolysis and filtering...\n")
  
  # Algorithm section 2: Experiment initialization
  for (protein_id in names(proteome)) {
    protein_seq <- proteome[[protein_id]]
    
    # Proteolysis: split at cleavage sites
    peptides <- proteolyze_protein(protein_seq, cleave)
    
    # Filter peptides that can attach to surface
    peptides <- filter_attachable_peptides(peptides, attachment)
    
    # Filter out unlabeled amino acids
    peptides <- filter_labeled_peptides(peptides, labels)
    
    peptides_by_protein[[protein_id]] <- peptides
  }
  
  if (verbose) cat("Running Monte Carlo simulation...\n")
  
  # Algorithm section 3: Monte Carlo simulation
  # Set up parallel processing
  if (parallel_cores > 1) {
    cl <- makeCluster(parallel_cores)
    clusterExport(cl, c("simulate_peptide", "peptides_by_protein", "labels", 
                        "attachment", "label_failure_prob", "edman_success_prob", 
                        "photobleaching_constant", "cycles"))
  }
  
  # Progress tracking
  total_proteins <- length(proteome)
  progress_counter <- 0
  
  for (protein_id in names(proteome)) {
    if (verbose && progress_counter %% 100 == 0) {
      cat(sprintf("Processing protein %d/%d (%s)...\n", 
                  progress_counter + 1, total_proteins, protein_id))
    }
    
    peptides <- peptides_by_protein[[protein_id]]
    
    if (length(peptides) == 0) {
      progress_counter <- progress_counter + 1
      next
    }
    
    # Simulate each peptide multiple times
    for (k in 1:simulation_depth) {
      for (peptide in peptides) {
        fluorosequence <- simulate_peptide(
          peptide = peptide,
          labels = labels,
          attachment = attachment,
          label_failure_prob = label_failure_prob,
          edman_success_prob = edman_success_prob,
          photobleaching_constant = photobleaching_constant,
          cycles = cycles
        )
        
        if (length(fluorosequence) > 0) {
          trie$insert_sequence(fluorosequence, protein_id)
        }
      }
    }
    
    progress_counter <- progress_counter + 1
  }
  
  if (parallel_cores > 1) {
    stopCluster(cl)
  }
  
  if (verbose) cat("Identifying proteins...\n")
  
  # Algorithm section 4: Count identified proteins
  identified_proteins <- identify_proteins(trie, min_observations, min_specificity)
  
  if (verbose) cat("Simulation complete!\n")
  
  # Compile results
  results <- list(
    identified_proteins = identified_proteins,
    total_proteins = total_proteins,
    identification_rate = length(identified_proteins) / total_proteins,
    trie_stats = list(
      total_nodes = trie$total_nodes,
      total_sequences = length(trie$recursive_traverse()) - 1  # Exclude root
    ),
    parameters = list(
      cleave = cleave,
      labels = labels,
      attachment = attachment,
      label_failure_prob = label_failure_prob,
      edman_success_prob = edman_success_prob,
      photobleaching_constant = photobleaching_constant,
      cycles = cycles,
      simulation_depth = simulation_depth,
      min_observations = min_observations,
      min_specificity = min_specificity
    )
  )
  
  return(results)
}

#' Proteolyze protein at cleavage sites
#'
#' @param protein_seq Character string representing protein sequence
#' @param cleave Character indicating cleavage amino acid
#' @return List of peptide sequences with position information
proteolyze_protein <- function(protein_seq, cleave) {
  # Split protein sequence at cleavage sites
  aa_vector <- strsplit(protein_seq, "")[[1]]
  peptides <- list()
  
  current_peptide <- list()
  current_position <- 1
  
  for (i in seq_along(aa_vector)) {
    aa <- aa_vector[i]
    
    # Add amino acid to current peptide
    current_peptide <- c(current_peptide, list(list(amino_acid = aa, position = current_position)))
    
    # If this is a cleavage site, finalize the peptide
    if (aa == cleave) {
      peptides <- c(peptides, list(current_peptide))
      current_peptide <- list()
    }
    
    current_position <- current_position + 1
  }
  
  # Add final peptide if it exists
  if (length(current_peptide) > 0) {
    peptides <- c(peptides, list(current_peptide))
  }
  
  return(peptides)
}

#' Filter peptides that can attach to surface
#'
#' @param peptides List of peptide sequences
#' @param attachment Character indicating attachment amino acid
#' @return List of attachable peptides
filter_attachable_peptides <- function(peptides, attachment) {
  attachable_peptides <- list()
  
  for (peptide in peptides) {
    # Check if peptide contains attachment amino acid
    has_attachment <- any(sapply(peptide, function(x) x$amino_acid == attachment))
    
    if (has_attachment) {
      attachable_peptides <- c(attachable_peptides, list(peptide))
    }
  }
  
  return(attachable_peptides)
}

#' Filter out unlabeled amino acids from peptides
#'
#' @param peptides List of peptide sequences
#' @param labels Named vector of amino acid labels
#' @return List of peptides with only labeled amino acids
filter_labeled_peptides <- function(peptides, labels) {
  labeled_peptides <- list()
  
  for (peptide in peptides) {
    labeled_peptide <- list()
    
    for (tuple in peptide) {
      if (tuple$amino_acid %in% names(labels)) {
        labeled_peptide <- c(labeled_peptide, list(tuple))
      }
    }
    
    if (length(labeled_peptide) > 0) {
      labeled_peptides <- c(labeled_peptides, list(labeled_peptide))
    }
  }
  
  return(labeled_peptides)
}

#' Simulate single peptide fluorosequencing
#'
#' @param peptide List of amino acid tuples
#' @param labels Named vector of amino acid labels
#' @param attachment Character indicating attachment amino acid
#' @param label_failure_prob Probability of label failure
#' @param edman_success_prob Probability of Edman success
#' @param photobleaching_constant Photobleaching constant
#' @param cycles Number of experimental cycles
#' @return List of fluorosequence tuples
simulate_peptide <- function(
  peptide,
  labels,
  attachment,
  label_failure_prob,
  edman_success_prob,
  photobleaching_constant,
  cycles
) {
  # Create working copy of peptide
  sequence <- peptide
  
  # Simulate fluorescent label failure
  sequence <- simulate_label_failure(sequence, label_failure_prob)
  
  # Simulate Edman degradation failure
  sequence <- simulate_edman_failure(sequence, edman_success_prob, attachment)
  
  # Simulate photobleaching
  sequence <- simulate_photobleaching(sequence, photobleaching_constant, cycles, attachment)
  
  # Sort sequence by final observation positions
  if (length(sequence) > 0) {
    sequence <- sequence[order(sapply(sequence, function(x) x$position))]
  }
  
  return(sequence)
}

#' Simulate fluorescent label failure
#'
#' @param sequence List of amino acid tuples
#' @param label_failure_prob Probability of label failure
#' @return List of successfully labeled amino acids
simulate_label_failure <- function(sequence, label_failure_prob) {
  successful_labels <- list()
  
  for (tuple in sequence) {
    if (runif(1) >= label_failure_prob) {
      successful_labels <- c(successful_labels, list(tuple))
    }
  }
  
  return(successful_labels)
}

#' Simulate Edman degradation failure
#'
#' @param sequence List of amino acid tuples
#' @param edman_success_prob Probability of Edman success
#' @param attachment Character indicating attachment amino acid
#' @return List of amino acids with adjusted positions due to Edman failure
simulate_edman_failure <- function(sequence, edman_success_prob, attachment) {
  if (length(sequence) == 0) return(sequence)
  
  cumulative_delay <- 0
  
  for (i in seq_along(sequence)) {
    tuple <- sequence[[i]]
    
    # Calculate distance between consecutive labels
    if (i == 1) {
      distance <- tuple$position
    } else {
      distance <- tuple$position - sequence[[i-1]]$position
    }
    
    # Sample delay from geometric distribution
    delay <- sample_edman_delay(distance, edman_success_prob)
    cumulative_delay <- cumulative_delay + delay
    
    # Update position with cumulative delay
    sequence[[i]]$position <- tuple$position + cumulative_delay
    
    # Stop Edman degradation at attachment site
    if (tuple$amino_acid == attachment) {
      # Adjust positions of remaining amino acids for photobleaching
      if (i < length(sequence)) {
        for (j in (i+1):length(sequence)) {
          sequence[[j]]$position <- sequence[[j]]$position + cumulative_delay
        }
      }
      break
    }
  }
  
  return(sequence)
}

#' Sample Edman degradation delay
#'
#' @param distance Distance between amino acids
#' @param edman_success_prob Probability of Edman success
#' @return Integer delay
sample_edman_delay <- function(distance, edman_success_prob) {
  if (distance <= 1) return(0)
  
  # Geometric distribution for number of failures before success
  delay <- rgeom(1, edman_success_prob)
  
  return(delay)
}

#' Simulate photobleaching
#'
#' @param sequence List of amino acid tuples
#' @param photobleaching_constant Photobleaching constant
#' @param cycles Number of experimental cycles
#' @param attachment Character indicating attachment amino acid
#' @return List of amino acids with photobleaching-adjusted positions
simulate_photobleaching <- function(sequence, photobleaching_constant, cycles, attachment) {
  if (length(sequence) == 0) return(sequence)
  
  # Find first attachment site
  first_attachment_idx <- which(sapply(sequence, function(x) x$amino_acid == attachment))[1]
  
  # Photobleach amino acids before first attachment
  if (!is.na(first_attachment_idx)) {
    for (i in 1:(first_attachment_idx - 1)) {
      sequence[[i]]$position <- simulate_photobleach_position(
        sequence[[i]]$position, photobleaching_constant, cycles
      )
    }
    
    # Photobleach amino acids after first attachment
    if (first_attachment_idx < length(sequence)) {
      for (i in (first_attachment_idx + 1):length(sequence)) {
        sequence[[i]]$position <- simulate_photobleach_position(
          cycles, photobleaching_constant, cycles
        )
      }
    }
  } else {
    # No attachment site found, photobleach all
    for (i in seq_along(sequence)) {
      sequence[[i]]$position <- simulate_photobleach_position(
        sequence[[i]]$position, photobleaching_constant, cycles
      )
    }
  }
  
  return(sequence)
}

#' Simulate photobleaching position
#'
#' @param original_position Original position of amino acid
#' @param photobleaching_constant Photobleaching constant
#' @param cycles Number of experimental cycles
#' @return Integer position when photobleaching occurs
simulate_photobleach_position <- function(original_position, photobleaching_constant, cycles) {
  if (photobleaching_constant == 0) return(original_position)
  
  exposures <- min(cycles, original_position)
  
  # Sample photobleaching time from exponential distribution
  photobleach_sample <- runif(1)
  accumulator <- 0
  
  for (k in 0:(exposures - 1)) {
    accumulator <- accumulator + exp(-photobleaching_constant * k)
    if (accumulator * (1 - exp(-photobleaching_constant)) >= photobleach_sample) {
      return(k + 1)
    }
  }
  
  return(original_position)
}

#' Identify proteins from trie
#'
#' @param trie FluoroTrie object
#' @param min_observations Minimum observations for protein ID
#' @param min_specificity Minimum specificity for protein ID
#' @return Character vector of identified protein IDs
identify_proteins <- function(trie, min_observations, min_specificity) {
  identified_proteins <- character()
  
  # Traverse all nodes in trie
  all_nodes <- trie$recursive_traverse()
  
  for (node in all_nodes) {
    if (!node$is_terminal) next
    
    # Calculate total observations for this fluorosequence
    total_observations <- sum(unlist(node$protein_counters))
    
    if (total_observations == 0) next
    
    # Check each protein for identification criteria
    for (protein_id in names(node$protein_counters)) {
      protein_count <- node$protein_counters[[protein_id]]
      specificity <- protein_count / total_observations
      
      if (protein_count >= min_observations && specificity >= min_specificity) {
        identified_proteins <- c(identified_proteins, protein_id)
      }
    }
  }
  
  return(unique(identified_proteins))
}

#' Visualize simulation results
#'
#' @param results List of simulation results
#' @param output_dir Directory to save plots (default: "figures/")
#' @param save_plots Logical indicating whether to save plots (default: TRUE)
#' @return List of ggplot objects
visualize_simulation_results <- function(results, output_dir = "figures/", save_plots = TRUE) {
  
  if (save_plots && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  plots <- list()
  
  # Plot 1: Identification rate summary
  identification_data <- data.frame(
    Category = c("Identified", "Not Identified"),
    Count = c(length(results$identified_proteins), 
              results$total_proteins - length(results$identified_proteins)),
    Percentage = c(results$identification_rate * 100, 
                   (1 - results$identification_rate) * 100)
  )
  
  p1 <- ggplot(identification_data, aes(x = Category, y = Count, fill = Category)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = paste0(round(Percentage, 1), "%")), 
              position = position_stack(vjust = 0.5)) +
    scale_fill_viridis_d() +
    labs(
      title = "Protein Identification Results",
      subtitle = paste("Total proteins:", results$total_proteins),
      x = "Identification Status",
      y = "Number of Proteins"
    ) +
    theme_minimal() +
    theme(legend.position = "none")
  
  plots$identification_summary <- p1
  
  if (save_plots) {
    ggsave(file.path(output_dir, "fluorosequencing_identification_summary.png"), 
           p1, width = 8, height = 6, dpi = 300)
  }
  
  # Plot 2: Parameter sensitivity (if multiple runs provided)
  # This would require multiple simulation runs with different parameters
  
  return(plots)
}

#' Generate simulation report
#'
#' @param results List of simulation results
#' @param output_file Output file path (default: "results/fluorosequencing_report.txt")
#' @return Invisible NULL
generate_simulation_report <- function(results, output_file = "results/fluorosequencing_report.txt") {
  
  if (!dir.exists(dirname(output_file))) {
    dir.create(dirname(output_file), recursive = TRUE)
  }
  
  report <- c(
    "Fluorosequencing Simulation Report",
    "=" = paste(rep("=", 50), collapse = ""),
    "",
    "Simulation Parameters:",
    sprintf("  Cleavage amino acid: %s", results$parameters$cleave),
    sprintf("  Labeled amino acids: %s", paste(names(results$parameters$labels), collapse = ", ")),
    sprintf("  Attachment amino acid: %s", results$parameters$attachment),
    sprintf("  Label failure probability: %.3f", results$parameters$label_failure_prob),
    sprintf("  Edman success probability: %.3f", results$parameters$edman_success_prob),
    sprintf("  Photobleaching constant: %.3f", results$parameters$photobleaching_constant),
    sprintf("  Number of cycles: %d", results$parameters$cycles),
    sprintf("  Simulation depth: %d", results$parameters$simulation_depth),
    "",
    "Results:",
    sprintf("  Total proteins: %d", results$total_proteins),
    sprintf("  Identified proteins: %d", length(results$identified_proteins)),
    sprintf("  Identification rate: %.2f%%", results$identification_rate * 100),
    "",
    "Trie Statistics:",
    sprintf("  Total nodes: %d", results$trie_stats$total_nodes),
    sprintf("  Unique fluorosequences: %d", results$trie_stats$total_sequences),
    "",
    "Identified Proteins:",
    paste("  ", results$identified_proteins, collapse = "\n")
  )
  
  writeLines(report, output_file)
  cat("Report saved to:", output_file, "\n")
  
  invisible(NULL)
}

# Main execution function
if (!interactive()) {
  main <- function() {
    # Load proteome data
    if (file.exists("human_proteome.fasta")) {
      proteome <- readAAStringSet("human_proteome.fasta")
    } else {
      # Create sample proteome for testing
      proteome <- AAStringSet(c(
        "PROTEIN1" = "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
        "PROTEIN2" = "MVKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC",
        "PROTEIN3" = "MKLLVLSLVLKMVQIVFGKHGIQVPVFKQMKGFFMVLVFLVVMKGC"
      ))
    }
    
    # Run simulation
    results <- simulate_fluorosequencing(
      proteome = proteome,
      simulation_depth = 50,  # Reduced for faster testing
      verbose = TRUE
    )
    
    # Generate visualizations
    plots <- visualize_simulation_results(results)
    
    # Generate report
    generate_simulation_report(results)
    
    return(results)
  }
  
  # Execute main function
  results <- main()
} 