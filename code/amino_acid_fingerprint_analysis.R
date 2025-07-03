# ==============================================================================
# AMINO ACID FINGERPRINT ANALYSIS MODULE
# ==============================================================================
# 
# This module analyzes optimal amino acid modification strategies for creating
# unique protein fingerprints in nanopore proteomics. It determines:
#   1. Minimum number of amino acids to modify for proteome-wide uniqueness
#   2. Optimal amino acids to target for maximum discriminatory power
#   3. Chemical feasibility and structural impact of modifications
#   4. Fingerprint diversity and collision analysis
#
# Chemical feasibility scores are based on peer-reviewed literature:
#   - Fischer, N.H., et al. (2023). "Chemical modification of proteins - challenges 
#     and trends at the start of the 2020s". Biomaterials Science, 11(3), 719-748.
#   - Koniev, O. & Wagner, A. (2015). "Developments and recent advancements in the 
#     field of endogenous amino acid selective bond forming reactions for bioconjugation". 
#     Chemical Society Reviews, 44, 5495-5551.
#   - Kalkhof, S. & Sinz, A. (2008). "Chances and pitfalls of chemical cross-linking 
#     with amine-reactive N-hydroxysuccinimide esters". Analytical and Bioanalytical 
#     Chemistry, 392, 305-312.
#
# REALISTIC MODIFICATION SIMULATION:
# This version incorporates real-world chemical modification limitations:
#   - Incomplete modification efficiency (50-90% typical range)
#   - Cross-reactivity and off-target modifications
#   - Amino acid accessibility factors
#   - Multiple modification attempts simulation
#
# Functions:
#   - analyze_aa_modification_strategy()
#   - calculate_fingerprint_uniqueness()
#   - simulate_modification_scenarios()
#   - simulate_realistic_modifications()  # NEW
#   - rank_amino_acids_for_modification()
#   - assess_chemical_feasibility()
#   - generate_fingerprint_recommendations()

library(dplyr)
library(ggplot2)
library(tidyr)
library(combinat)
library(gridExtra)
library(viridis)

# ==============================================================================
# MAIN ANALYSIS FUNCTION
# ==============================================================================

#' Comprehensive Amino Acid Modification Strategy Analysis
#'
#' Determines optimal amino acid modification strategy for creating unique
#' protein fingerprints in nanopore proteomics applications.
#'
#' @param proteome_df Data frame with protein sequences and properties
#' @param target_uniqueness Target uniqueness threshold (default: 0.99)
#' @param max_modifications Maximum number of amino acids to consider (default: 8)
#' @param include_chemical_assessment Include chemical feasibility analysis
#' @param realistic_simulation Use realistic modification efficiency (default: TRUE)
#' @param n_simulation_runs Number of simulation runs for realistic modeling (default: 100)
#'
#' @return List containing comprehensive analysis results
#' @export
analyze_aa_modification_strategy <- function(proteome_df, 
                                           target_uniqueness = 0.99,
                                           max_modifications = 8,
                                           include_chemical_assessment = TRUE,
                                           realistic_simulation = TRUE,
                                           n_simulation_runs = 100) {
  
  cat("=== AMINO ACID FINGERPRINT ANALYSIS ===\n")
  cat("Analyzing modification strategies for", nrow(proteome_df), "proteins\n")
  cat("Target uniqueness:", target_uniqueness * 100, "%\n")
  cat("Max modifications to consider:", max_modifications, "\n")
  cat("Realistic simulation:", ifelse(realistic_simulation, "ENABLED", "DISABLED"), "\n")
  if (realistic_simulation) {
    cat("Simulation runs:", n_simulation_runs, "\n")
  }
  cat("\n")
  
  # 1. Calculate amino acid frequencies and distributions
  cat("Analyzing amino acid distributions...\n")
  aa_analysis <- analyze_amino_acid_distributions(proteome_df)
  
  # 2. Rank amino acids by modification potential
  cat("Ranking amino acids for modification potential...\n")
  aa_rankings <- rank_amino_acids_for_modification(aa_analysis, proteome_df)
  
  # 3. Simulate different modification scenarios
  cat("Simulating modification scenarios...\n")
  modification_scenarios <- simulate_modification_scenarios(
    proteome_df, aa_rankings, max_modifications, target_uniqueness
  )
  
  # 4. Calculate fingerprint uniqueness for each scenario
  cat("Calculating fingerprint uniqueness...\n")
  if (realistic_simulation) {
    uniqueness_results <- calculate_realistic_scenario_uniqueness(
      proteome_df, modification_scenarios, aa_rankings, n_simulation_runs
    )
  } else {
    uniqueness_results <- calculate_scenario_uniqueness(
      proteome_df, modification_scenarios
    )
  }
  
  # 5. Chemical feasibility assessment
  chemical_assessment <- NULL
  if (include_chemical_assessment) {
    cat("Assessing chemical feasibility...\n")
    chemical_assessment <- assess_chemical_feasibility(aa_rankings)
  }
  
  # 6. Generate final recommendations
  cat("Generating recommendations...\n")
  recommendations <- generate_fingerprint_recommendations(
    uniqueness_results, aa_rankings, chemical_assessment, target_uniqueness
  )
  
  # 7. Create visualizations
  cat("Creating visualizations...\n")
  visualizations <- create_fingerprint_visualizations(
    aa_analysis, uniqueness_results, recommendations, realistic_simulation
  )
  
  results <- list(
    amino_acid_analysis = aa_analysis,
    amino_acid_rankings = aa_rankings,
    modification_scenarios = modification_scenarios,
    uniqueness_results = uniqueness_results,
    chemical_assessment = chemical_assessment,
    recommendations = recommendations,
    visualizations = visualizations,
    parameters = list(
      target_uniqueness = target_uniqueness,
      max_modifications = max_modifications,
      n_proteins = nrow(proteome_df),
      realistic_simulation = realistic_simulation,
      n_simulation_runs = n_simulation_runs
    )
  )
  
  cat("\n=== ANALYSIS COMPLETE ===\n")
  print_summary_results(results)
  
  return(results)
}

# ==============================================================================
# AMINO ACID DISTRIBUTION ANALYSIS
# ==============================================================================

#' Analyze amino acid distributions across proteome
#' @param proteome_df Proteome data frame
#' @return List with distribution statistics
analyze_amino_acid_distributions <- function(proteome_df) {
  
  # Standard amino acids
  amino_acids <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", 
                   "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
  
  # Calculate frequencies for each protein
  aa_frequencies <- data.frame(
    protein_id = 1:nrow(proteome_df),
    stringsAsFactors = FALSE
  )
  
  for (aa in amino_acids) {
    counts <- stringr::str_count(proteome_df$sequence, aa)
    lengths <- nchar(proteome_df$sequence)
    aa_frequencies[[paste0(aa, "_count")]] <- counts
    aa_frequencies[[paste0(aa, "_freq")]] <- counts / lengths
  }
  
  # Calculate distribution statistics
  distribution_stats <- data.frame(
    amino_acid = amino_acids,
    stringsAsFactors = FALSE
  )
  
  for (aa in amino_acids) {
    freq_col <- paste0(aa, "_freq")
    count_col <- paste0(aa, "_count")
    
    # Frequency statistics
    distribution_stats[distribution_stats$amino_acid == aa, "mean_freq"] <- 
      mean(aa_frequencies[[freq_col]], na.rm = TRUE)
    distribution_stats[distribution_stats$amino_acid == aa, "median_freq"] <- 
      median(aa_frequencies[[freq_col]], na.rm = TRUE)
    distribution_stats[distribution_stats$amino_acid == aa, "sd_freq"] <- 
      sd(aa_frequencies[[freq_col]], na.rm = TRUE)
    distribution_stats[distribution_stats$amino_acid == aa, "cv_freq"] <- 
      sd(aa_frequencies[[freq_col]], na.rm = TRUE) / mean(aa_frequencies[[freq_col]], na.rm = TRUE)
    
    # Count statistics
    distribution_stats[distribution_stats$amino_acid == aa, "mean_count"] <- 
      mean(aa_frequencies[[count_col]], na.rm = TRUE)
    distribution_stats[distribution_stats$amino_acid == aa, "proteins_with_aa"] <- 
      sum(aa_frequencies[[count_col]] > 0)
    distribution_stats[distribution_stats$amino_acid == aa, "proteins_without_aa"] <- 
      sum(aa_frequencies[[count_col]] == 0)
    distribution_stats[distribution_stats$amino_acid == aa, "presence_freq"] <- 
      sum(aa_frequencies[[count_col]] > 0) / nrow(aa_frequencies)
  }
  
  # Add biochemical properties
  distribution_stats <- add_biochemical_properties(distribution_stats)
  
  return(list(
    frequencies = aa_frequencies,
    statistics = distribution_stats,
    total_proteins = nrow(proteome_df)
  ))
}

#' Add biochemical properties to amino acid statistics
#' @param stats_df Statistics data frame
#' @return Enhanced statistics data frame
add_biochemical_properties <- function(stats_df) {
  
  # Biochemical classifications
  hydrophobic <- c("A", "I", "L", "M", "F", "W", "V")
  polar <- c("S", "T", "N", "Q")
  charged_positive <- c("K", "R", "H")
  charged_negative <- c("D", "E")
  aromatic <- c("F", "Y", "W")
  sulfur_containing <- c("C", "M")
  
  stats_df$hydrophobic <- stats_df$amino_acid %in% hydrophobic
  stats_df$polar <- stats_df$amino_acid %in% polar
  stats_df$charged_positive <- stats_df$amino_acid %in% charged_positive
  stats_df$charged_negative <- stats_df$amino_acid %in% charged_negative
  stats_df$aromatic <- stats_df$amino_acid %in% aromatic
  stats_df$sulfur_containing <- stats_df$amino_acid %in% sulfur_containing
  
  # Side chain volume (approximate, in Å³)
  volumes <- c(A = 67, R = 148, N = 96, D = 91, C = 86, E = 109, Q = 114, G = 48,
               H = 118, I = 124, L = 124, K = 135, M = 124, F = 135, P = 90, S = 73,
               T = 93, W = 163, Y = 141, V = 105)
  
  stats_df$side_chain_volume <- volumes[stats_df$amino_acid]
  
  # Literature-based chemical modification feasibility (1-5 scale)
  # Based on Fischer et al. (2023), Koniev & Wagner (2015), Kalkhof & Sinz (2008)
  # Tier 1 (5/5): Lysine, Cysteine - most reliable bioconjugation targets
  # Tier 2 (4/5): Arginine, Asp, Glu, His - well-established chemistry
  # Tier 3 (3/5): Tyr, Trp, Met, Ser, Thr - moderate feasibility
  # Tier 4 (2/5): Asn, Gln, Phe - limited specific chemistry
  # Tier 5 (1/5): Ala, Gly, Ile, Leu, Pro, Val - minimal modification options
  modification_scores <- c(
    A = 1,  # Minimal - no specific side chain chemistry
    R = 4,  # High - glyoxal, phenylglyoxal modifications (Koniev & Wagner, 2015)
    N = 2,  # Low - deamidation requires harsh conditions
    D = 4,  # High - EDC/NHS coupling, carbodiimide chemistry (Fischer et al., 2023)
    C = 5,  # Highest - maleimides, iodoacetamides, disulfide formation (literature consensus)
    E = 4,  # High - carboxyl group modifications, EDC coupling
    Q = 2,  # Low - limited specific chemistry, deamidation-based
    G = 1,  # Minimal - no side chain for modification
    H = 4,  # High - photo-oxidation, imidazole-specific chemistry (pH dependent)
    I = 1,  # Minimal - hydrophobic, limited specific chemistry
    L = 1,  # Minimal - hydrophobic, limited specific chemistry  
    K = 5,  # Highest - NHS esters, isothiocyanates, aldehydes (Kalkhof & Sinz, 2008)
    M = 3,  # Moderate - oxidation reactions, but can affect stability
    F = 2,  # Low - limited aromatic-specific chemistry
    P = 1,  # Minimal - structural constraints limit accessibility
    S = 3,  # Moderate - periodate oxidation, hydroxyl modifications
    T = 3,  # Moderate - periodate oxidation, hydroxyl modifications
    W = 3,  # Moderate - photo-oxidation, but harsh on protein structure
    Y = 3,  # Moderate - diazonium coupling, phenol modifications
    V = 1   # Minimal - hydrophobic, limited specific chemistry
  )
  
  stats_df$modification_feasibility <- modification_scores[stats_df$amino_acid]
  
  # Add realistic modification efficiency parameters based on literature
  # These reflect real-world modification success rates and cross-reactivity
  modification_efficiency <- get_realistic_modification_parameters()
  
  for (i in 1:nrow(stats_df)) {
    aa <- stats_df$amino_acid[i]
    if (aa %in% names(modification_efficiency)) {
      params <- modification_efficiency[[aa]]
      stats_df$target_efficiency[i] <- params$target_efficiency
      stats_df$selectivity_ratio[i] <- params$selectivity_ratio
      stats_df$accessibility_factor[i] <- params$accessibility_factor
      # Store cross-reactivity as a simplified score (sum of cross-reaction probabilities)
      if (length(params$cross_reactivity) > 0) {
        stats_df$cross_reactivity_score[i] <- sum(params$cross_reactivity)
      } else {
        stats_df$cross_reactivity_score[i] <- 0
      }
    }
  }
  
  return(stats_df)
}

#' Get realistic modification parameters based on literature
#' @return List of modification parameters for each amino acid
get_realistic_modification_parameters <- function() {
  
  # Literature-based modification efficiency parameters
  # Based on our earlier discussion and bioconjugation literature
  
  list(
    # Tier 1: High efficiency, high selectivity (Gold standards)
    K = list(
      target_efficiency = 0.85,    # 85% of lysines modified (NHS esters)
      selectivity_ratio = 0.90,    # 90% selectivity for lysine vs other nucleophiles
      accessibility_factor = 0.70, # ~70% of lysines are surface accessible
      cross_reactivity = c("S" = 0.15, "T" = 0.12, "Y" = 0.08) # Cross-reactions
    ),
    C = list(
      target_efficiency = 0.90,    # 90% efficiency (maleimides/iodoacetamides)
      selectivity_ratio = 0.95,    # Very high selectivity for thiols
      accessibility_factor = 0.80, # Most cysteines accessible if not in disulfides
      cross_reactivity = c("M" = 0.05) # Minor methionine oxidation
    ),
    
    # Tier 2: Good efficiency, moderate selectivity
    D = list(
      target_efficiency = 0.75,    # 75% efficiency (EDC/NHS coupling)
      selectivity_ratio = 0.85,    # Good selectivity for carboxyl groups
      accessibility_factor = 0.75, # Surface carboxyl groups accessible
      cross_reactivity = c("E" = 0.10, "N" = 0.05, "Q" = 0.05)
    ),
    E = list(
      target_efficiency = 0.75,    # Similar to aspartic acid
      selectivity_ratio = 0.85,
      accessibility_factor = 0.75,
      cross_reactivity = c("D" = 0.10, "N" = 0.05, "Q" = 0.05)
    ),
    R = list(
      target_efficiency = 0.70,    # 70% efficiency (glyoxal modifications)
      selectivity_ratio = 0.80,    # Moderate selectivity
      accessibility_factor = 0.65, # Guanidinium groups often buried
      cross_reactivity = c("K" = 0.15, "H" = 0.10)
    ),
    H = list(
      target_efficiency = 0.65,    # pH dependent, moderate efficiency
      selectivity_ratio = 0.75,    # pH affects selectivity
      accessibility_factor = 0.60, # Often in active sites, less accessible
      cross_reactivity = c("R" = 0.10, "K" = 0.08)
    ),
    
    # Tier 3: Moderate efficiency, lower selectivity
    Y = list(
      target_efficiency = 0.60,    # 60% efficiency (diazonium coupling)
      selectivity_ratio = 0.70,    # Moderate selectivity
      accessibility_factor = 0.55, # Aromatic residues often buried
      cross_reactivity = c("W" = 0.20, "F" = 0.10, "H" = 0.05)
    ),
    W = list(
      target_efficiency = 0.55,    # Harsh conditions, protein damage risk
      selectivity_ratio = 0.65,
      accessibility_factor = 0.45, # Often buried in hydrophobic cores
      cross_reactivity = c("Y" = 0.20, "F" = 0.15, "M" = 0.10)
    ),
    M = list(
      target_efficiency = 0.70,    # Oxidation reactions fairly efficient
      selectivity_ratio = 0.80,    # Good selectivity for sulfur
      accessibility_factor = 0.60, # Often in hydrophobic regions
      cross_reactivity = c("C" = 0.10, "W" = 0.08)
    ),
    S = list(
      target_efficiency = 0.50,    # Periodate oxidation, moderate efficiency
      selectivity_ratio = 0.60,    # Cross-reacts with other hydroxyl groups
      accessibility_factor = 0.70, # Small, often surface accessible
      cross_reactivity = c("T" = 0.30, "Y" = 0.15, "K" = 0.10)
    ),
    T = list(
      target_efficiency = 0.50,    # Similar to serine
      selectivity_ratio = 0.60,
      accessibility_factor = 0.70,
      cross_reactivity = c("S" = 0.30, "Y" = 0.15, "K" = 0.10)
    ),
    
    # Tier 4: Low efficiency, poor selectivity
    N = list(
      target_efficiency = 0.35,    # Deamidation requires harsh conditions
      selectivity_ratio = 0.50,    # Poor selectivity
      accessibility_factor = 0.65, # Often surface accessible
      cross_reactivity = c("Q" = 0.40, "D" = 0.20, "E" = 0.15)
    ),
    Q = list(
      target_efficiency = 0.35,    # Similar challenges to asparagine
      selectivity_ratio = 0.50,
      accessibility_factor = 0.65,
      cross_reactivity = c("N" = 0.40, "D" = 0.20, "E" = 0.15)
    ),
    F = list(
      target_efficiency = 0.25,    # Limited aromatic chemistry
      selectivity_ratio = 0.40,
      accessibility_factor = 0.40, # Often buried
      cross_reactivity = c("Y" = 0.30, "W" = 0.20)
    ),
    
    # Tier 5: Minimal modification potential
    A = list(
      target_efficiency = 0.10,    # Only backbone modifications
      selectivity_ratio = 0.30,
      accessibility_factor = 0.50,
      cross_reactivity = c()
    ),
    G = list(
      target_efficiency = 0.10,    # No side chain
      selectivity_ratio = 0.30,
      accessibility_factor = 0.50,
      cross_reactivity = c()
    ),
    I = list(
      target_efficiency = 0.15,    # Hydrophobic, limited chemistry
      selectivity_ratio = 0.35,
      accessibility_factor = 0.30,
      cross_reactivity = c("L" = 0.20, "V" = 0.15)
    ),
    L = list(
      target_efficiency = 0.15,
      selectivity_ratio = 0.35,
      accessibility_factor = 0.30,
      cross_reactivity = c("I" = 0.20, "V" = 0.15)
    ),
    V = list(
      target_efficiency = 0.15,
      selectivity_ratio = 0.35,
      accessibility_factor = 0.35,
      cross_reactivity = c("I" = 0.15, "L" = 0.15)
    ),
    P = list(
      target_efficiency = 0.05,    # Structural constraints
      selectivity_ratio = 0.25,
      accessibility_factor = 0.20, # Often in turns, constrained
      cross_reactivity = c()
    )
  )
}

# ==============================================================================
# AMINO ACID RANKING FOR MODIFICATION
# ==============================================================================

#' Rank amino acids by their potential for creating unique fingerprints
#' @param aa_analysis Amino acid distribution analysis results
#' @param proteome_df Proteome data frame
#' @return Ranked amino acids with scores
rank_amino_acids_for_modification <- function(aa_analysis, proteome_df) {
  
  stats <- aa_analysis$statistics
  
  # Calculate discriminatory power score for each amino acid
  stats$discriminatory_score <- calculate_discriminatory_power(aa_analysis, proteome_df)
  
  # Calculate modification utility score
  stats$utility_score <- calculate_modification_utility(stats)
  
  # Calculate combined ranking score
  stats$combined_score <- (
    0.4 * scale_to_01(stats$discriminatory_score) +
    0.3 * scale_to_01(stats$cv_freq) +  # Higher variation = better discrimination
    0.2 * scale_to_01(stats$modification_feasibility) +
    0.1 * scale_to_01(stats$presence_freq)  # Present in most proteins
  )
  
  # Rank amino acids
  ranked_aa <- stats %>%
    arrange(desc(combined_score)) %>%
    mutate(rank = row_number())
  
  return(ranked_aa)
}

#' Calculate discriminatory power for each amino acid
#' @param aa_analysis Amino acid analysis results
#' @param proteome_df Proteome data frame
#' @return Discriminatory power scores
calculate_discriminatory_power <- function(aa_analysis, proteome_df) {
  
  amino_acids <- aa_analysis$statistics$amino_acid
  discriminatory_scores <- numeric(length(amino_acids))
  
  for (i in seq_along(amino_acids)) {
    aa <- amino_acids[i]
    freq_col <- paste0(aa, "_freq")
    frequencies <- aa_analysis$frequencies[[freq_col]]
    
    # Calculate how well this amino acid separates proteins
    # Use entropy-based measure of information content
    # Bin frequencies and calculate entropy
    bins <- seq(0, max(frequencies), length.out = 11)
    hist_counts <- hist(frequencies, breaks = bins, plot = FALSE)$counts
    probabilities <- hist_counts / sum(hist_counts)
    probabilities <- probabilities[probabilities > 0]  # Remove zero probabilities
    
    # Calculate entropy (higher = more discriminatory)
    entropy <- -sum(probabilities * log2(probabilities))
    discriminatory_scores[i] <- entropy
  }
  
  return(discriminatory_scores)
}

#' Calculate modification utility score
#' @param stats Statistics data frame
#' @return Utility scores
calculate_modification_utility <- function(stats) {
  
  # Factors that make an amino acid attractive for modification:
  # 1. High modification feasibility
  # 2. Present in most proteins (high presence_freq)
  # 3. Good variability across proteins (high cv_freq)
  # 4. Intermediate frequency (not too rare, not too common)
  
  utility_score <- (
    stats$modification_feasibility / 5 +  # Normalize to 0-1
    stats$presence_freq +
    pmin(stats$cv_freq * 2, 1) +  # Cap at 1
    (1 - abs(stats$mean_freq - 0.1)) * 2  # Prefer ~10% frequency
  ) / 4
  
  return(utility_score)
}

#' Scale values to 0-1 range
#' @param x Numeric vector
#' @return Scaled vector
scale_to_01 <- function(x) {
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

# ==============================================================================
# MODIFICATION SCENARIO SIMULATION
# ==============================================================================

#' Simulate different amino acid modification scenarios
#' @param proteome_df Proteome data frame
#' @param aa_rankings Ranked amino acids
#' @param max_modifications Maximum modifications to consider
#' @param target_uniqueness Target uniqueness threshold
#' @return List of modification scenarios
simulate_modification_scenarios <- function(proteome_df, aa_rankings, 
                                          max_modifications, target_uniqueness) {
  
  scenarios <- list()
  
  # Test scenarios with increasing numbers of modifications
  for (n_mods in 1:max_modifications) {
    cat("  Simulating scenarios with", n_mods, "modifications...\n")
    
    if (n_mods <= 5) {
      # For small numbers, test all combinations of top amino acids
      top_aa <- head(aa_rankings$amino_acid, min(10, nrow(aa_rankings)))
      combinations <- combn(top_aa, n_mods, simplify = FALSE)
      
      # Limit to reasonable number of combinations for analysis
      if (length(combinations) > 50) {
        combinations <- sample(combinations, 50)
      }
    } else {
      # For larger numbers, use greedy selection from top amino acids
      combinations <- list(head(aa_rankings$amino_acid, n_mods))
    }
    
    scenarios[[paste0("n_", n_mods)]] <- combinations
  }
  
  return(scenarios)
}

# ==============================================================================
# UNIQUENESS CALCULATION
# ==============================================================================

#' Calculate fingerprint uniqueness for modification scenarios
#' @param proteome_df Proteome data frame
#' @param scenarios Modification scenarios
#' @return Uniqueness results for each scenario
calculate_scenario_uniqueness <- function(proteome_df, scenarios) {
  
  results <- data.frame()
  
  for (scenario_name in names(scenarios)) {
    cat("  Analyzing", scenario_name, "...\n")
    
    combinations <- scenarios[[scenario_name]]
    
    for (i in seq_along(combinations)) {
      aa_set <- combinations[[i]]
      
      # Generate fingerprints for this amino acid combination
      fingerprints <- generate_fingerprints(proteome_df, aa_set)
      
      # Calculate uniqueness metrics
      uniqueness_metrics <- calculate_uniqueness_metrics(fingerprints)
      
      # Store results
      result_row <- data.frame(
        scenario = scenario_name,
        combination_id = i,
        n_modifications = length(aa_set),
        amino_acids = paste(aa_set, collapse = ","),
        n_unique_fingerprints = uniqueness_metrics$n_unique,
        total_proteins = nrow(proteome_df),
        uniqueness_fraction = uniqueness_metrics$uniqueness_fraction,
        collision_rate = uniqueness_metrics$collision_rate,
        mean_bin_size = uniqueness_metrics$mean_bin_size,
        max_bin_size = uniqueness_metrics$max_bin_size,
        stringsAsFactors = FALSE
      )
      
      results <- rbind(results, result_row)
    }
  }
  
  return(results)
}

#' Generate protein fingerprints based on amino acid modifications
#' @param proteome_df Proteome data frame
#' @param aa_set Amino acids to use for fingerprints
#' @return Fingerprint data frame
generate_fingerprints <- function(proteome_df, aa_set) {
  
  fingerprints <- data.frame(
    protein_id = 1:nrow(proteome_df),
    stringsAsFactors = FALSE
  )
  
  # Calculate counts for each amino acid in the set
  for (aa in aa_set) {
    counts <- stringr::str_count(proteome_df$sequence, aa)
    fingerprints[[aa]] <- counts
  }
  
  # Create composite fingerprint string
  fingerprint_cols <- aa_set
  fingerprints$fingerprint <- apply(fingerprints[, fingerprint_cols, drop = FALSE], 1, 
                                  function(x) paste(x, collapse = "-"))
  
  return(fingerprints)
}

#' Calculate uniqueness metrics for fingerprints
#' @param fingerprints Fingerprint data frame
#' @return List of uniqueness metrics
calculate_uniqueness_metrics <- function(fingerprints) {
  
  # Count unique fingerprints
  fingerprint_counts <- table(fingerprints$fingerprint)
  n_unique <- sum(fingerprint_counts == 1)
  n_total <- nrow(fingerprints)
  
  # Calculate collision statistics
  collision_rate <- 1 - (length(fingerprint_counts) / n_total)
  mean_bin_size <- mean(fingerprint_counts)
  max_bin_size <- max(fingerprint_counts)
  
  return(list(
    n_unique = n_unique,
    uniqueness_fraction = n_unique / n_total,
    collision_rate = collision_rate,
    mean_bin_size = mean_bin_size,
    max_bin_size = max_bin_size
  ))
}

# ==============================================================================
# CHEMICAL FEASIBILITY ASSESSMENT
# ==============================================================================

#' Assess chemical feasibility of amino acid modifications
#' @param aa_rankings Ranked amino acids
#' @return Chemical feasibility assessment with literature-based strategies
assess_chemical_feasibility <- function(aa_rankings) {
  
  # Literature-based chemical modification strategies for each amino acid
  # References: Fischer et al. (2023), Koniev & Wagner (2015), Kalkhof & Sinz (2008)
  modification_strategies <- list(
    A = list(
      strategy = "N-terminal acetylation (limited side chain options)", 
      feasibility = 1, 
      selectivity = 1,
      reference = "Fischer et al. (2023)"
    ),
    R = list(
      strategy = "Glyoxal/phenylglyoxal modification of guanidinium", 
      feasibility = 4, 
      selectivity = 4,
      reference = "Koniev & Wagner (2015)"
    ),
    N = list(
      strategy = "Deamidation-based modifications (harsh conditions)", 
      feasibility = 2, 
      selectivity = 2,
      reference = "Fischer et al. (2023)"
    ),
    D = list(
      strategy = "EDC/NHS carboxyl group coupling", 
      feasibility = 4, 
      selectivity = 4,
      reference = "Fischer et al. (2023)"
    ),
    C = list(
      strategy = "Maleimide/iodoacetamide thiol modification", 
      feasibility = 5, 
      selectivity = 5,
      reference = "Koniev & Wagner (2015) - gold standard"
    ),
    E = list(
      strategy = "EDC/NHS carboxyl group coupling", 
      feasibility = 4, 
      selectivity = 4,
      reference = "Fischer et al. (2023)"
    ),
    Q = list(
      strategy = "Deamidation/transglutaminase modifications", 
      feasibility = 2, 
      selectivity = 2,
      reference = "Fischer et al. (2023)"
    ),
    G = list(
      strategy = "No side chain - backbone modifications only", 
      feasibility = 1, 
      selectivity = 1,
      reference = "N/A"
    ),
    H = list(
      strategy = "Photo-oxidation/imidazole-specific chemistry", 
      feasibility = 4, 
      selectivity = 3,
      reference = "Fischer et al. (2023) - pH dependent"
    ),
    I = list(
      strategy = "Limited hydrophobic modifications", 
      feasibility = 1, 
      selectivity = 1,
      reference = "Fischer et al. (2023)"
    ),
    L = list(
      strategy = "Limited hydrophobic modifications", 
      feasibility = 1, 
      selectivity = 1,
      reference = "Fischer et al. (2023)"
    ),
    K = list(
      strategy = "NHS esters/isothiocyanates (amino group)", 
      feasibility = 5, 
      selectivity = 5,
      reference = "Kalkhof & Sinz (2008) - most widely used"
    ),
    M = list(
      strategy = "Oxidation to methionine sulfoxide", 
      feasibility = 3, 
      selectivity = 4,
      reference = "Fischer et al. (2023)"
    ),
    F = list(
      strategy = "Limited aromatic modifications", 
      feasibility = 2, 
      selectivity = 2,
      reference = "Fischer et al. (2023)"
    ),
    P = list(
      strategy = "Structural constraints limit modifications", 
      feasibility = 1, 
      selectivity = 1,
      reference = "Fischer et al. (2023)"
    ),
    S = list(
      strategy = "Periodate oxidation/hydroxyl modifications", 
      feasibility = 3, 
      selectivity = 3,
      reference = "Fischer et al. (2023)"
    ),
    T = list(
      strategy = "Periodate oxidation/hydroxyl modifications", 
      feasibility = 3, 
      selectivity = 3,
      reference = "Fischer et al. (2023)"
    ),
    W = list(
      strategy = "Photo-oxidation/indole modifications", 
      feasibility = 3, 
      selectivity = 3,
      reference = "Fischer et al. (2023) - can be harsh"
    ),
    Y = list(
      strategy = "Diazonium coupling/phenol modifications", 
      feasibility = 3, 
      selectivity = 4,
      reference = "Fischer et al. (2023)"
    ),
    V = list(
      strategy = "Limited hydrophobic modifications", 
      feasibility = 1, 
      selectivity = 1,
      reference = "Fischer et al. (2023)"
    )
  )
  
  # Add chemical information to rankings
  chemical_info <- aa_rankings
  
  for (i in 1:nrow(chemical_info)) {
    aa <- chemical_info$amino_acid[i]
    if (aa %in% names(modification_strategies)) {
      strategy_info <- modification_strategies[[aa]]
      chemical_info$modification_strategy[i] <- strategy_info$strategy
      chemical_info$chemical_feasibility[i] <- strategy_info$feasibility
      chemical_info$chemical_selectivity[i] <- strategy_info$selectivity
      chemical_info$literature_reference[i] <- strategy_info$reference
    }
  }
  
  return(chemical_info)
}

# ==============================================================================
# RECOMMENDATIONS GENERATION
# ==============================================================================

#' Generate final recommendations for amino acid modifications
#' @param uniqueness_results Uniqueness analysis results
#' @param aa_rankings Amino acid rankings
#' @param chemical_assessment Chemical feasibility assessment
#' @param target_uniqueness Target uniqueness threshold
#' @return Recommendations list
generate_fingerprint_recommendations <- function(uniqueness_results, aa_rankings, 
                                               chemical_assessment, target_uniqueness) {
  
  # Find minimum number of modifications needed
  min_modifications <- find_minimum_modifications(uniqueness_results, target_uniqueness)
  
  # Find best amino acid combinations
  best_combinations <- find_best_combinations(uniqueness_results, chemical_assessment)
  
  # Generate specific recommendations
  recommendations <- list(
    minimum_modifications = min_modifications,
    best_combinations = best_combinations,
    top_amino_acids = head(aa_rankings, 10),
    chemical_priorities = if (!is.null(chemical_assessment)) {
      head(chemical_assessment[order(-chemical_assessment$chemical_feasibility, 
                                    -chemical_assessment$combined_score), ], 10)
    } else NULL
  )
  
  return(recommendations)
}

#' Find minimum number of modifications needed for target uniqueness
#' @param uniqueness_results Uniqueness results
#' @param target_uniqueness Target uniqueness threshold
#' @return Minimum modification analysis
find_minimum_modifications <- function(uniqueness_results, target_uniqueness) {
  
  # Find best result for each number of modifications
  best_by_n_mods <- uniqueness_results %>%
    group_by(n_modifications) %>%
    summarise(
      best_uniqueness = max(uniqueness_fraction),
      best_combination = amino_acids[which.max(uniqueness_fraction)],
      .groups = 'drop'
    ) %>%
    arrange(n_modifications)
  
  # Find minimum number that achieves target
  achieving_target <- best_by_n_mods[best_by_n_mods$best_uniqueness >= target_uniqueness, ]
  
  if (nrow(achieving_target) > 0) {
    min_needed <- min(achieving_target$n_modifications)
    best_achieving <- achieving_target[achieving_target$n_modifications == min_needed, ]
  } else {
    min_needed <- NA
    best_achieving <- tail(best_by_n_mods, 1)  # Best available
  }
  
  return(list(
    minimum_needed = min_needed,
    achieves_target = !is.na(min_needed),
    best_available = best_achieving,
    progression = best_by_n_mods
  ))
}

#' Find best amino acid combinations considering all factors
#' @param uniqueness_results Uniqueness results
#' @param chemical_assessment Chemical assessment (optional)
#' @return Best combinations
find_best_combinations <- function(uniqueness_results, chemical_assessment = NULL) {
  
  # Score combinations based on uniqueness and feasibility
  scored_results <- uniqueness_results
  
  if (!is.null(chemical_assessment)) {
    # Add chemical feasibility scores
    scored_results$chemical_score <- sapply(scored_results$amino_acids, function(aa_list) {
      aa_vec <- unlist(strsplit(aa_list, ","))
      mean(chemical_assessment$chemical_feasibility[chemical_assessment$amino_acid %in% aa_vec], na.rm = TRUE)
    })
    
    # Combined score: uniqueness + chemical feasibility
    scored_results$combined_score <- (
      0.7 * scored_results$uniqueness_fraction +
      0.3 * (scored_results$chemical_score / 5)
    )
  } else {
    scored_results$combined_score <- scored_results$uniqueness_fraction
  }
  
  # Find top combinations for each number of modifications
  best_combinations <- scored_results %>%
    group_by(n_modifications) %>%
    top_n(3, combined_score) %>%
    arrange(n_modifications, desc(combined_score)) %>%
    ungroup()
  
  return(best_combinations)
}

# ==============================================================================
# VISUALIZATION FUNCTIONS
# ==============================================================================

#' Create comprehensive visualizations for fingerprint analysis
#' @param aa_analysis Amino acid analysis
#' @param uniqueness_results Uniqueness results
#' @param recommendations Recommendations
#' @param realistic_simulation Whether realistic simulation was used
#' @return List of plots
create_fingerprint_visualizations <- function(aa_analysis, uniqueness_results, 
                                            recommendations, realistic_simulation = FALSE) {
  
  plots <- list()
  
  # 1. Amino acid frequency distribution
  plots$aa_frequencies <- create_aa_frequency_plot(aa_analysis)
  
  # 2. Modification scenarios comparison
  plots$uniqueness_by_modifications <- create_uniqueness_plot(uniqueness_results, realistic_simulation)
  
  # 3. Top amino acid rankings
  plots$aa_rankings <- create_ranking_plot(recommendations$top_amino_acids)
  
  # 4. Chemical feasibility heatmap
  if (!is.null(recommendations$chemical_priorities)) {
    plots$chemical_feasibility <- create_chemical_feasibility_plot(recommendations$chemical_priorities)
  }
  
  # 5. Minimum modifications analysis
  plots$minimum_modifications <- create_minimum_modifications_plot(recommendations$minimum_modifications)
  
  # 6. Realistic modification parameters (if available)
  if (realistic_simulation && !is.null(aa_analysis$statistics$target_efficiency)) {
    plots$modification_efficiency <- create_modification_efficiency_plot(aa_analysis$statistics)
  }
  
  # 7. Uncertainty analysis (if realistic simulation)
  if (realistic_simulation && "sd_uniqueness_fraction" %in% names(uniqueness_results)) {
    plots$uncertainty_analysis <- create_uncertainty_plot(uniqueness_results)
  }
  
  return(plots)
}

#' Create amino acid frequency distribution plot
#' @param aa_analysis Amino acid analysis results
#' @return ggplot object
create_aa_frequency_plot <- function(aa_analysis) {
  
  stats <- aa_analysis$statistics
  
  ggplot(stats, aes(x = reorder(amino_acid, mean_freq), y = mean_freq)) +
    geom_col(aes(fill = modification_feasibility), alpha = 0.8) +
    geom_errorbar(aes(ymin = mean_freq - sd_freq, ymax = mean_freq + sd_freq), 
                  width = 0.2, alpha = 0.7) +
    scale_fill_viridis_c(name = "Modification\nFeasibility") +
    labs(title = "Amino Acid Frequencies Across Proteome",
         subtitle = "Error bars show standard deviation",
         x = "Amino Acid", y = "Mean Frequency") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

#' Create uniqueness by modifications plot
#' @param uniqueness_results Uniqueness results
#' @param realistic_simulation Whether realistic simulation was used
#' @return ggplot object
create_uniqueness_plot <- function(uniqueness_results, realistic_simulation = FALSE) {
  
  # Summarize by number of modifications
  if (realistic_simulation && "sd_uniqueness_fraction" %in% names(uniqueness_results)) {
    # Use realistic simulation results with uncertainty
    summary_data <- uniqueness_results %>%
      group_by(n_modifications) %>%
      summarise(
        mean_uniqueness = mean(mean_uniqueness_fraction),
        max_uniqueness = max(max_uniqueness_fraction),
        min_uniqueness = min(min_uniqueness_fraction),
        sd_uniqueness = mean(sd_uniqueness_fraction),
        .groups = 'drop'
      )
    
    p <- ggplot(summary_data, aes(x = n_modifications)) +
      geom_ribbon(aes(ymin = pmax(0, mean_uniqueness - sd_uniqueness), 
                      ymax = pmin(1, mean_uniqueness + sd_uniqueness)), 
                  alpha = 0.2, fill = "orange") +
      geom_ribbon(aes(ymin = min_uniqueness, ymax = max_uniqueness), 
                  alpha = 0.3, fill = "blue") +
      geom_line(aes(y = max_uniqueness), color = "blue", size = 1.2, linetype = "dashed") +
      geom_line(aes(y = mean_uniqueness), color = "red", size = 1.2) +
      geom_point(aes(y = max_uniqueness), color = "blue", size = 2) +
      geom_point(aes(y = mean_uniqueness), color = "red", size = 2) +
      labs(subtitle = "Red = mean uniqueness, Blue = maximum uniqueness, Orange = ±1 SD uncertainty")
    
  } else {
    # Use standard results
    summary_data <- uniqueness_results %>%
      group_by(n_modifications) %>%
      summarise(
        mean_uniqueness = mean(uniqueness_fraction),
        max_uniqueness = max(uniqueness_fraction),
        min_uniqueness = min(uniqueness_fraction),
        .groups = 'drop'
      )
    
    p <- ggplot(summary_data, aes(x = n_modifications)) +
      geom_ribbon(aes(ymin = min_uniqueness, ymax = max_uniqueness), 
                  alpha = 0.3, fill = "blue") +
      geom_line(aes(y = max_uniqueness), color = "blue", size = 1.2, linetype = "dashed") +
      geom_line(aes(y = mean_uniqueness), color = "red", size = 1.2) +
      geom_point(aes(y = max_uniqueness), color = "blue", size = 2) +
      geom_point(aes(y = mean_uniqueness), color = "red", size = 2) +
      labs(subtitle = "Red = mean uniqueness, Blue = maximum uniqueness")
  }
  
  p <- p +
    geom_hline(yintercept = 0.99, linetype = "dotted", color = "green", size = 1) +
    scale_x_continuous(breaks = 1:8) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = paste("Protein Fingerprint Uniqueness vs Number of Modifications",
                      ifelse(realistic_simulation, "(Realistic Simulation)", "(Perfect Modification)")),
         x = "Number of Amino Acids Modified", 
         y = "Uniqueness (% of proteins with unique fingerprints)") +
    theme_minimal()
  
  return(p)
}

#' Create amino acid ranking plot
#' @param top_aa Top amino acids data
#' @return ggplot object
create_ranking_plot <- function(top_aa) {
  
  ggplot(top_aa, aes(x = reorder(amino_acid, combined_score), y = combined_score)) +
    geom_col(aes(fill = modification_feasibility), alpha = 0.8) +
    geom_text(aes(label = rank), hjust = -0.2, size = 3) +
    scale_fill_viridis_c(name = "Chemical\nFeasibility") +
    coord_flip() +
    labs(title = "Top 10 Amino Acids for Modification",
         subtitle = "Ranked by combined discriminatory power and feasibility",
         x = "Amino Acid", y = "Combined Score") +
    theme_minimal()
}

#' Create chemical feasibility heatmap
#' @param chemical_priorities Chemical priority data
#' @return ggplot object
create_chemical_feasibility_plot <- function(chemical_priorities) {
  
  plot_data <- chemical_priorities %>%
    select(amino_acid, chemical_feasibility, chemical_selectivity, combined_score) %>%
    pivot_longer(cols = -amino_acid, names_to = "metric", values_to = "value")
  
  ggplot(plot_data, aes(x = amino_acid, y = metric, fill = value)) +
    geom_tile() +
    scale_fill_viridis_c(name = "Score") +
    labs(title = "Chemical Modification Feasibility Heatmap",
         x = "Amino Acid", y = "Metric") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

#' Create minimum modifications analysis plot
#' @param min_mods_analysis Minimum modifications analysis
#' @return ggplot object
create_minimum_modifications_plot <- function(min_mods_analysis) {
  
  progression_data <- min_mods_analysis$progression
  
  ggplot(progression_data, aes(x = n_modifications, y = best_uniqueness)) +
    geom_line(size = 1.2, color = "blue") +
    geom_point(size = 3, color = "blue") +
    geom_hline(yintercept = 0.99, linetype = "dashed", color = "red") +
    scale_x_continuous(breaks = 1:max(progression_data$n_modifications)) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "Path to 99% Protein Uniqueness",
         subtitle = paste("Minimum needed:", 
                         ifelse(is.na(min_mods_analysis$minimum_needed), 
                                "Not achieved with tested modifications", 
                                paste(min_mods_analysis$minimum_needed, "modifications"))),
         x = "Number of Modifications", y = "Best Achievable Uniqueness") +
    theme_minimal()
}

#' Create modification efficiency visualization
#' @param aa_stats Amino acid statistics with efficiency parameters
#' @return ggplot object
create_modification_efficiency_plot <- function(aa_stats) {
  
  # Prepare data for plotting
  plot_data <- aa_stats %>%
    select(amino_acid, target_efficiency, accessibility_factor, modification_feasibility) %>%
    mutate(
      effective_efficiency = target_efficiency * accessibility_factor,
      feasibility_normalized = modification_feasibility / 5
    ) %>%
    pivot_longer(cols = c("target_efficiency", "accessibility_factor", "effective_efficiency", "feasibility_normalized"),
                 names_to = "metric", values_to = "value") %>%
    mutate(
      metric = case_when(
        metric == "target_efficiency" ~ "Target Efficiency",
        metric == "accessibility_factor" ~ "Accessibility Factor", 
        metric == "effective_efficiency" ~ "Effective Efficiency",
        metric == "feasibility_normalized" ~ "Chemical Feasibility"
      )
    )
  
  ggplot(plot_data, aes(x = amino_acid, y = metric, fill = value)) +
    geom_tile() +
    scale_fill_viridis_c(name = "Score", labels = scales::percent) +
    labs(title = "Realistic Amino Acid Modification Parameters",
         subtitle = "Based on bioconjugation literature and chemical properties",
         x = "Amino Acid", y = "Parameter") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

#' Create uncertainty analysis plot for realistic simulations
#' @param uniqueness_results Uniqueness results with uncertainty measures
#' @return ggplot object
create_uncertainty_plot <- function(uniqueness_results) {
  
  # Focus on scenarios with moderate number of modifications
  plot_data <- uniqueness_results %>%
    filter(n_modifications >= 2, n_modifications <= 6) %>%
    mutate(
      cv_uniqueness = sd_uniqueness_fraction / mean_uniqueness_fraction,
      scenario_label = paste0(n_modifications, " mods: ", 
                             substr(amino_acids, 1, 10), 
                             ifelse(nchar(amino_acids) > 10, "...", ""))
    )
  
  ggplot(plot_data, aes(x = mean_uniqueness_fraction, y = sd_uniqueness_fraction)) +
    geom_point(aes(color = factor(n_modifications), size = mean_unique_fingerprints), alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.3) +
    scale_color_viridis_d(name = "# Modifications") +
    scale_size_continuous(name = "Mean Unique\nProteins") +
    scale_x_continuous(labels = scales::percent) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "Modification Strategy Uncertainty Analysis",
         subtitle = "Relationship between mean performance and variability",
         x = "Mean Uniqueness Fraction", 
         y = "Standard Deviation of Uniqueness") +
    theme_minimal()
}

# ==============================================================================
# SUMMARY AND REPORTING
# ==============================================================================

#' Print summary of analysis results
#' @param results Analysis results
print_summary_results <- function(results) {
  
  cat("\n=== AMINO ACID FINGERPRINT ANALYSIS SUMMARY ===\n\n")
  
  # Basic statistics
  cat("PROTEOME STATISTICS:\n")
  cat("  Total proteins analyzed:", results$parameters$n_proteins, "\n")
  cat("  Target uniqueness:", results$parameters$target_uniqueness * 100, "%\n\n")
  
  # Top amino acids for modification
  cat("TOP 5 AMINO ACIDS FOR MODIFICATION:\n")
  top_5 <- head(results$amino_acid_rankings, 5)
  for (i in 1:nrow(top_5)) {
    cat(sprintf("  %d. %s (score: %.3f, feasibility: %d/5)\n", 
                i, top_5$amino_acid[i], top_5$combined_score[i], 
                top_5$modification_feasibility[i]))
  }
  cat("\n")
  
  # Minimum modifications needed
  min_needed <- results$recommendations$minimum_modifications
  cat("MINIMUM MODIFICATIONS ANALYSIS:\n")
  if (min_needed$achieves_target) {
    cat("  Minimum amino acids needed:", min_needed$minimum_needed, "\n")
    cat("  Best combination:", min_needed$best_available$best_combination, "\n")
    cat("  Achieves uniqueness:", 
        sprintf("%.1f%%", min_needed$best_available$best_uniqueness * 100), "\n")
  } else {
    cat("  Target uniqueness not achieved with tested modifications\n")
    cat("  Best achieved:", 
        sprintf("%.1f%%", min_needed$best_available$best_uniqueness * 100), "\n")
    cat("  With", min_needed$best_available$n_modifications, "modifications:", 
        min_needed$best_available$best_combination, "\n")
  }
  
  cat("\n=== END SUMMARY ===\n")
}

# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

# Helper function for enumerate (since R doesn't have it built-in)
enumerate <- function(x) {
  return(seq_along(x))
}

# ==============================================================================
# REALISTIC MODIFICATION SIMULATION
# ==============================================================================

#' Calculate fingerprint uniqueness with realistic modification efficiency
#' @param proteome_df Proteome data frame
#' @param scenarios Modification scenarios
#' @param aa_rankings Amino acid rankings with modification parameters
#' @param n_runs Number of simulation runs
#' @return Uniqueness results with realistic modification modeling
calculate_realistic_scenario_uniqueness <- function(proteome_df, scenarios, aa_rankings, n_runs = 100) {
  
  results <- data.frame()
  
  for (scenario_name in names(scenarios)) {
    cat("  Realistically analyzing", scenario_name, "...\n")
    
    combinations <- scenarios[[scenario_name]]
    
    for (i in seq_along(combinations)) {
      aa_set <- combinations[[i]]
      
      # Run multiple simulations to account for stochastic modification
      simulation_results <- replicate(n_runs, {
        # Generate realistic fingerprints with incomplete modifications
        fingerprints <- generate_realistic_fingerprints(proteome_df, aa_set, aa_rankings)
        
        # Calculate uniqueness metrics
        calculate_uniqueness_metrics(fingerprints)
      }, simplify = FALSE)
      
      # Aggregate simulation results
      uniqueness_fractions <- sapply(simulation_results, function(x) x$uniqueness_fraction)
      collision_rates <- sapply(simulation_results, function(x) x$collision_rate)
      n_uniques <- sapply(simulation_results, function(x) x$n_unique)
      
      # Store aggregated results
      result_row <- data.frame(
        scenario = scenario_name,
        combination_id = i,
        n_modifications = length(aa_set),
        amino_acids = paste(aa_set, collapse = ","),
        mean_unique_fingerprints = mean(n_uniques),
        sd_unique_fingerprints = sd(n_uniques),
        total_proteins = nrow(proteome_df),
        mean_uniqueness_fraction = mean(uniqueness_fractions),
        sd_uniqueness_fraction = sd(uniqueness_fractions),
        min_uniqueness_fraction = min(uniqueness_fractions),
        max_uniqueness_fraction = max(uniqueness_fractions),
        mean_collision_rate = mean(collision_rates),
        sd_collision_rate = sd(collision_rates),
        # Keep original column names for compatibility
        uniqueness_fraction = mean(uniqueness_fractions),
        collision_rate = mean(collision_rates),
        n_unique_fingerprints = mean(n_uniques),
        mean_bin_size = mean(sapply(simulation_results, function(x) x$mean_bin_size)),
        max_bin_size = mean(sapply(simulation_results, function(x) x$max_bin_size)),
        stringsAsFactors = FALSE
      )
      
      results <- rbind(results, result_row)
    }
  }
  
  return(results)
}

#' Generate realistic protein fingerprints with incomplete modifications
#' @param proteome_df Proteome data frame
#' @param aa_set Amino acids to target for modification
#' @param aa_rankings Amino acid rankings with modification parameters
#' @return Fingerprint data frame with realistic modification simulation
generate_realistic_fingerprints <- function(proteome_df, aa_set, aa_rankings) {
  
  fingerprints <- data.frame(
    protein_id = 1:nrow(proteome_df),
    stringsAsFactors = FALSE
  )
  
  # For each target amino acid, simulate realistic modification
  for (aa in aa_set) {
    # Get modification parameters for this amino acid
    aa_params <- aa_rankings[aa_rankings$amino_acid == aa, ]
    if (nrow(aa_params) == 0) next
    
    target_efficiency <- aa_params$target_efficiency[1]
    accessibility_factor <- aa_params$accessibility_factor[1]
    
    # Calculate actual counts for each protein
    actual_counts <- numeric(nrow(proteome_df))
    
    for (i in 1:nrow(proteome_df)) {
      sequence <- proteome_df$sequence[i]
      
      # Count target amino acid
      target_count <- stringr::str_count(sequence, aa)
      
      # Apply accessibility factor (not all are accessible)
      accessible_count <- rbinom(1, target_count, accessibility_factor)
      
      # Apply modification efficiency to accessible residues
      modified_count <- rbinom(1, accessible_count, target_efficiency)
      
      # Add cross-reactivity effects (off-target modifications)
      cross_reactive_additions <- simulate_cross_reactivity(sequence, aa, aa_rankings)
      modified_count <- modified_count + cross_reactive_additions
      
      actual_counts[i] <- modified_count
    }
    
    fingerprints[[aa]] <- actual_counts
  }
  
  # Create composite fingerprint string
  fingerprint_cols <- aa_set
  fingerprints$fingerprint <- apply(fingerprints[, fingerprint_cols, drop = FALSE], 1, 
                                  function(x) paste(x, collapse = "-"))
  
  return(fingerprints)
}

#' Simulate cross-reactivity effects for amino acid modifications
#' @param sequence Protein sequence
#' @param target_aa Target amino acid
#' @param aa_rankings Amino acid parameters
#' @return Number of additional modifications due to cross-reactivity
simulate_cross_reactivity <- function(sequence, target_aa, aa_rankings) {
  
  cross_reactive_count <- 0
  
  # For NHS esters (if targeting K), also modify some S, T, Y
  if (target_aa == "K") {
    s_count <- stringr::str_count(sequence, "S")
    t_count <- stringr::str_count(sequence, "T")
    y_count <- stringr::str_count(sequence, "Y")
    
    # NHS esters show significant cross-reactivity (from our literature discussion)
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, s_count, 0.15) +  # 15% of serines
      rbinom(1, t_count, 0.12) +  # 12% of threonines  
      rbinom(1, y_count, 0.08)    # 8% of tyrosines
  }
  
  # For maleimides (if targeting C), some methionine oxidation
  if (target_aa == "C") {
    m_count <- stringr::str_count(sequence, "M")
    cross_reactive_count <- cross_reactive_count + rbinom(1, m_count, 0.05)
  }
  
  # For carboxyl modifications (D, E), some cross-reactivity with amides
  if (target_aa %in% c("D", "E")) {
    n_count <- stringr::str_count(sequence, "N")
    q_count <- stringr::str_count(sequence, "Q")
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, n_count, 0.05) + 
      rbinom(1, q_count, 0.05)
  }
  
  # For aromatic modifications, cross-reactivity between aromatic residues
  if (target_aa == "Y") {
    w_count <- stringr::str_count(sequence, "W")
    f_count <- stringr::str_count(sequence, "F")
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, w_count, 0.10) + 
      rbinom(1, f_count, 0.05)
  }
  
  if (target_aa == "W") {
    y_count <- stringr::str_count(sequence, "Y")
    f_count <- stringr::str_count(sequence, "F")
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, y_count, 0.15) + 
      rbinom(1, f_count, 0.10)
  }
  
  # For hydroxyl modifications (S, T), cross-reactivity
  if (target_aa == "S") {
    t_count <- stringr::str_count(sequence, "T")
    y_count <- stringr::str_count(sequence, "Y")
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, t_count, 0.20) + 
      rbinom(1, y_count, 0.08)
  }
  
  if (target_aa == "T") {
    s_count <- stringr::str_count(sequence, "S")
    y_count <- stringr::str_count(sequence, "Y")
    cross_reactive_count <- cross_reactive_count + 
      rbinom(1, s_count, 0.20) + 
      rbinom(1, y_count, 0.08)
  }
  
  return(cross_reactive_count)
} 