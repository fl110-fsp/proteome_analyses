# nanopore_coverage.R
# Calculate nanopore sequencing coverage and detection for blood proteome
#
# This script provides functions to:
#   1. Calculate molecules per protein in 1 pL
#   2. Estimate reads required to see every protein at least once
#   3. Estimate coverage for a given number of reads
#   4. Repeat after depleting the top 5% most abundant proteins

library(readxl)
library(dplyr)
library(ggplot2)
library(httr)
library(jsonlite)

# Constants
AVOGADRO <- 6.02214076e23 # molecules/mol
PG_PER_G <- 1e12
L_PER_PL <- 1e-12
G_PER_PG <- 1e-12

# ---- User parameters ----
# Loading volume in microliters (uL)
loading_volume_uL <- 50  # Change this value as needed
loading_volume_L <- loading_volume_uL * 1e-6 # microliter range

#' Read protein concentration data
#' @param file Path to Excel file
#' @return tibble with columns: Gene, ENSG_ID, Conc_pg_L
read_protein_conc <- function(file) {
  df <- readxl::read_excel(file)
  df <- df %>%
    dplyr::rename(
      Gene = Gene,
      ENSG_ID = `ENSG ID`,
      Conc_pg_L = `Conc [pg/L]`
    ) %>%
    dplyr::select(Gene, ENSG_ID, Conc_pg_L)
  return(df)
}

#' Calculate number of molecules in loaded volume for each protein
#' @param df Dataframe with Conc_pg_L and est_mw (g/mol)
#' @param loading_volume_L Volume loaded (in liters)
#' @return Dataframe with new column: molecules_per_sample
calc_molecules_per_sample <- function(df, loading_volume_L) {
  avg_MW <- 50000 # g/mol
  df <- df %>%
    mutate(
      MW = ifelse(!is.na(est_mw), est_mw, avg_MW),
      grams_per_sample = Conc_pg_L * G_PER_PG * loading_volume_L,
      moles_per_sample = grams_per_sample / MW,
      molecules_per_sample = moles_per_sample * AVOGADRO
    )
  return(df)
}

#' Coupon collector: expected reads to see every protein at least once
#' @param molecules Vector of molecules per protein (nonzero)
#' @return Expected number of reads
coupon_collector_reads <- function(molecules) {
  molecules <- molecules[!is.na(molecules) & molecules > 0]
  n <- length(molecules)
  if (n == 0) return(NA_real_)
  probs <- molecules / sum(molecules)
  expected_reads <- sum(1 / probs)
  return(expected_reads)
}

#' Coverage: expected fraction of proteins seen with N reads
#' @param molecules Vector of molecules per protein (nonzero)
#' @param N_reads Number of reads
#' @return Expected fraction of proteins observed at least once
expected_coverage <- function(molecules, N_reads) {
  probs <- molecules / sum(molecules)
  # For each protein, probability it is NOT seen in N_reads: (1 - p)^N_reads
  p_not_seen <- (1 - probs)^N_reads
  coverage <- 1 - mean(p_not_seen)
  return(coverage)
}

#' Deplete top X% or top N most abundant proteins by reducing their abundance
#' @param df Dataframe with molecules_per_sample
#' @param top Fraction (0 < top < 1, e.g., 0.05 for top 5%) or integer (number of proteins to deplete, e.g., 10)
#' @param depletion_fraction Fraction to reduce abundance (e.g., 0.9 means reduce by 90%)
#' @return Dataframe with depleted proteins' abundance reduced
remove_top_abundant <- function(df, top = 0.05, depletion_fraction = 0.9) {
  n <- nrow(df)
  if (length(top) != 1 || (!is.numeric(top))) stop("top must be a single numeric value")
  if (top < 1) {
    n_deplete <- ceiling(n * top)
  } else {
    n_deplete <- min(as.integer(top), n)
  }
  # Find indices of top proteins
  idx <- order(df$molecules_per_sample, decreasing = TRUE)[1:n_deplete]
  # Reduce their abundance
  df$molecules_per_sample[idx] <- df$molecules_per_sample[idx] * (1 - depletion_fraction)
  return(df)
}

#' Simulate nanopore detection: highlight new proteins and use molecules_per_sample
#' @param all_df Data frame with columns: Gene, molecules_per_sample, source ("blood" or "unseen")
#' @param N_reads Number of nanopore reads
#' @param detection_threshold Probability threshold for calling a protein detected (e.g., 0.5)
#' @return List with detection probabilities and summary
simulate_detection_with_source <- function(all_df, N_reads = 4e7, detection_threshold = 0.5) {
  probs <- all_df$molecules_per_sample / sum(all_df$molecules_per_sample)
  prob_seen <- 1 - (1 - probs)^N_reads
  all_df$prob_seen <- prob_seen
  detected <- sum(prob_seen > detection_threshold)
  list(
    all_df = all_df,
    detected = detected,
    total = nrow(all_df),
    detection_fraction = detected / nrow(all_df)
  )
}

#' Sensitivity analysis: detection probability for unseen proteins across abundance range
#' @param observed_df Data frame with columns: Gene, molecules_per_sample
#' @param all_genes Vector of all protein gene names (observed + unseen)
#' @param N_reads Number of nanopore reads
#' @param n_points Number of abundance points to sample per protein
#' @return Data frame with columns: Gene, abundance, prob_seen
sensitivity_analysis_unseen <- function(observed_df, all_genes, N_reads = 4e7, n_points = 100) {
  observed_genes <- observed_df$Gene
  unseen_genes <- setdiff(all_genes, observed_genes)
  min_abundance <- min(observed_df$molecules_per_sample, na.rm = TRUE)
  median_abundance <- median(observed_df$molecules_per_sample, na.rm = TRUE)
  # Prepare output
  results <- list()
  for (gene in unseen_genes) {
    abundances <- seq(min_abundance, median_abundance, length.out = n_points)
    for (ab in abundances) {
      # Add this abundance to the observed distribution
      all_abundances <- c(observed_df$molecules_per_sample, ab)
      p_new <- ab / sum(all_abundances)
      prob_seen <- 1 - (1 - p_new)^N_reads
      results[[length(results) + 1]] <- data.frame(Gene = gene, abundance = ab, prob_seen = prob_seen)
    }
  }
  do.call(rbind, results)
}

#' Identify proteins likely to be missed given N reads
#' @param molecules Vector of molecule counts for each protein
#' @param N_reads Number of nanopore reads
#' @param threshold Probability threshold for considering a protein "likely missed" (default 0.1)
#' @return Data frame with columns: Gene, molecules, probability, p_missed, likely_missed
identify_missed_proteins <- function(molecules, N_reads, threshold = 0.1) {
  # Calculate probabilities
  probs <- molecules / sum(molecules)
  
  # Calculate probability of NOT seeing each protein
  p_missed <- (1 - probs)^N_reads
  
  # Create result data frame
  result <- data.frame(
    molecules = molecules,
    probability = probs,
    p_missed = p_missed,
    likely_missed = p_missed > threshold
  )
  
  # Sort by probability of being missed (highest first)
  result <- result[order(result$p_missed, decreasing = TRUE), ]
  
  return(result)
}

#' Identify proteins likely to be missed given N reads (with gene names)
#' @param df Data frame with columns: Gene, molecules_per_sample
#' @param N_reads Number of nanopore reads
#' @param threshold Probability threshold for considering a protein "likely missed" (default 0.1)
#' @return Data frame with columns: Gene, molecules_per_sample, probability, p_missed, likely_missed
identify_missed_proteins_df <- function(df, N_reads, threshold = 0.1) {
  # Calculate probabilities
  probs <- df$molecules_per_sample / sum(df$molecules_per_sample)
  
  # Calculate probability of NOT seeing each protein
  p_missed <- (1 - probs)^N_reads
  
  # Create result data frame
  result <- df %>%
    dplyr::mutate(
      probability = probs,
      p_missed = p_missed,
      likely_missed = p_missed > threshold
    ) %>%
    dplyr::arrange(desc(p_missed))
  
  return(result)
}

#' Generate a predicted squiggle for a protein sequence (hard-coded AA properties, current drop model)
#'
#' This function simulates a nanopore-like squiggle for a protein by sliding a window of size k along the sequence and computing a composite signal from the total charge and total side chain volume in each window.
#' The composite signal is a weighted sum: squiggle = w_charge * total_charge + w_volume * total_volume.
#' The open pore current is normalized to 0; the squiggle represents the drop in current (negative values) as the protein blocks the pore.
#'
#' @param protein_seq Character string, amino acid sequence.
#' @param k Integer, window size.
#' @param w_charge Numeric, weight for charge in the composite signal.
#' @param w_volume Numeric, weight for side chain volume in the composite signal.
#' @return Tibble with columns: window_start, center_pos, total_charge, total_volume, squiggle.
predicted_squiggle <- function(protein_seq, k = 5, w_charge = 1, w_volume = 1) {
  # Hard-coded side chain charges at pH 7.4
  aa_charge <- c(
    A = 0, R = 1, N = 0, D = -1, C = 0, Q = 0, E = -1, G = 0,
    H = 0.1, I = 0, L = 0, K = 1, M = 0, F = 0, P = 0, S = 0,
    T = 0, W = 0, Y = 0, V = 0
  )
  # Hard-coded side chain volumes (Å³)
  aa_sidechain_volume <- c(
    A =  67,  R = 148, N = 96,  D = 91,  C = 86,  Q = 114, E = 109, G = 48,
    H = 118, I = 124, L = 124, K = 135, M = 124, F = 135, P = 90,  S = 73,
    T = 93,  W = 163, Y = 141, V = 105
  )
  
  # Calculate maximum possible values for normalization
  max_charge <- max(abs(aa_charge)) * k  # Maximum charge for a k-mer
  max_volume <- max(aa_sidechain_volume) * k  # Maximum volume for a k-mer
  
  n <- nchar(protein_seq)
  traces <- vector("list", max(0, n - k + 1))
  for (i in seq_len(n - k + 1)) {
    kmer <- substr(protein_seq, i, i + k - 1)
    aa_seq <- strsplit(kmer, "")[[1]]
    charge_vec <- aa_charge[aa_seq]
    volume_vec <- aa_sidechain_volume[aa_seq]
    traces[[i]] <- tibble::tibble(
      window_start = i,
      center_pos = i + floor((k - 1) / 2),
      total_charge = sum(charge_vec, na.rm = TRUE),
      total_volume = sum(volume_vec, na.rm = TRUE)
    )
  }
  window_summary <- dplyr::bind_rows(traces) %>%
    dplyr::mutate(
      squiggle = -1 * (w_charge * total_charge / max_charge + w_volume * total_volume / max_volume) # negative: current drop
    )
  return(window_summary)
}

#' Build machine learning model to predict protein concentrations
#' @param training_df Data frame with known concentrations (must have Gene, Conc_pg_L, and protein features)
#' @param proteome_df Full proteome data frame with protein features
#' @param model_type Type of model to use ("random_forest", "xgboost", "linear", "svm")
#' @param test_fraction Fraction of data to use for testing (default 0.2)
#' @return List containing trained model, predictions, and performance metrics
build_concentration_predictor <- function(training_df, proteome_df, model_type = "random_forest", test_fraction = 0.2) {
  
  # Ensure required packages are loaded
  if (!requireNamespace("caret", quietly = TRUE)) {
    stop("Package 'caret' is required. Please install it.")
  }
  
  # Prepare training data with features
  training_features <- training_df %>%
    dplyr::left_join(proteome_df, by = c("Gene" = "official_symbol")) %>%
    dplyr::filter(!is.na(Conc_pg_L)) %>%
    dplyr::mutate(
      log_conc = log10(Conc_pg_L + 1),  # Log transform concentration
      est_mw = length * 110,  # Estimated molecular weight
      charge_density = net_charge / length,  # Charge per amino acid
      hydrophobic_ratio = stringr::str_count(sequence, "[AILMFWV]") / length,  # Hydrophobic amino acids
      polar_ratio = stringr::str_count(sequence, "[STNQ]") / length,  # Polar amino acids
      charged_ratio = stringr::str_count(sequence, "[DEKRH]") / length,  # Charged amino acids
      aromatic_ratio = stringr::str_count(sequence, "[FYW]") / length,  # Aromatic amino acids
      small_ratio = stringr::str_count(sequence, "[AG]") / length,  # Small amino acids
      proline_ratio = stringr::str_count(sequence, "P") / length,  # Proline content
      cysteine_ratio = stringr::str_count(sequence, "C") / length,  # Cysteine content
      glycine_ratio = stringr::str_count(sequence, "G") / length,  # Glycine content
      alanine_ratio = stringr::str_count(sequence, "A") / length,  # Alanine content
      valine_ratio = stringr::str_count(sequence, "V") / length,  # Valine content
      leucine_ratio = stringr::str_count(sequence, "L") / length,  # Leucine content
      isoleucine_ratio = stringr::str_count(sequence, "I") / length,  # Isoleucine content
      serine_ratio = stringr::str_count(sequence, "S") / length,  # Serine content
      threonine_ratio = stringr::str_count(sequence, "T") / length,  # Threonine content
      asparagine_ratio = stringr::str_count(sequence, "N") / length,  # Asparagine content
      glutamine_ratio = stringr::str_count(sequence, "Q") / length,  # Glutamine content
      aspartate_ratio = stringr::str_count(sequence, "D") / length,  # Aspartate content
      glutamate_ratio = stringr::str_count(sequence, "E") / length,  # Glutamate content
      lysine_ratio = stringr::str_count(sequence, "K") / length,  # Lysine content
      arginine_ratio = stringr::str_count(sequence, "R") / length,  # Arginine content
      histidine_ratio = stringr::str_count(sequence, "H") / length,  # Histidine content
      phenylalanine_ratio = stringr::str_count(sequence, "F") / length,  # Phenylalanine content
      tyrosine_ratio = stringr::str_count(sequence, "Y") / length,  # Tyrosine content
      tryptophan_ratio = stringr::str_count(sequence, "W") / length,  # Tryptophan content
      methionine_ratio = stringr::str_count(sequence, "M") / length   # Methionine content
    ) %>%
    dplyr::select(
      Gene, Conc_pg_L, log_conc, length, net_charge, pI, est_mw, charge_density,
      hydrophobic_ratio, polar_ratio, charged_ratio, aromatic_ratio, small_ratio,
      proline_ratio, cysteine_ratio, glycine_ratio, alanine_ratio, valine_ratio,
      leucine_ratio, isoleucine_ratio, serine_ratio, threonine_ratio, asparagine_ratio,
      glutamine_ratio, aspartate_ratio, glutamate_ratio, lysine_ratio, arginine_ratio,
      histidine_ratio, phenylalanine_ratio, tyrosine_ratio, tryptophan_ratio, methionine_ratio
    ) %>%
    dplyr::filter(!is.na(log_conc)) %>%  # Remove any rows with missing target values
    na.omit()  # Remove any rows with missing values in any column
  
  # Check if we have enough data after cleaning
  if (nrow(training_features) < 10) {
    stop("Not enough complete data after removing missing values. Check your data quality.")
  }
  
  cat("Training data size after cleaning:", nrow(training_features), "proteins\n")
  
  # Define feature columns (exclude target and identifier columns)
  feature_cols <- setdiff(colnames(training_features), c("Gene", "Conc_pg_L", "log_conc"))
  
  # Split data into training and testing sets
  set.seed(123)
  train_idx <- caret::createDataPartition(training_features$log_conc, p = 1 - test_fraction, list = FALSE)
  train_data <- training_features[train_idx, ]
  test_data <- training_features[-train_idx, ]
  
  # Prepare training control
  ctrl <- caret::trainControl(
    method = "cv",
    number = 5,
    verboseIter = TRUE
  )
  
  # Train model based on type
  if (model_type == "random_forest") {
    model <- caret::train(
      log_conc ~ .,
      data = train_data[, c("log_conc", feature_cols)],
      method = "rf",
      trControl = ctrl,
      tuneLength = 5
    )
  } else if (model_type == "xgboost") {
    if (!requireNamespace("xgboost", quietly = TRUE)) {
      stop("Package 'xgboost' is required for xgboost model. Please install it.")
    }
    
    # Define comprehensive hyperparameter search grid
    xgb_grid <- expand.grid(
      nrounds = c(100, 200, 300, 500),
      max_depth = c(3, 4, 5, 6),
      eta = c(0.01, 0.05, 0.1, 0.2, 0.3),
      gamma = c(0, 0.1, 0.2),
      colsample_bytree = c(0.6, 0.8, 1.0),
      min_child_weight = c(1, 3, 5),
      subsample = c(0.8, 0.9, 1.0)
    )
    
    # Use more comprehensive training control
    xgb_ctrl <- caret::trainControl(
      method = "cv",
      number = 5,
      verboseIter = TRUE,
      returnResamp = "all",
      savePredictions = TRUE
    )
    
    model <- caret::train(
      log_conc ~ .,
      data = train_data[, c("log_conc", feature_cols)],
      method = "xgbTree",
      trControl = xgb_ctrl,
      tuneGrid = xgb_grid,
      metric = "RMSE",
      maximize = FALSE
    )
    
    # Print best hyperparameters
    cat("Best XGBoost hyperparameters:\n")
    print(model$bestTune)
    cat("Best RMSE:", min(model$results$RMSE), "\n")
    cat("Best R_square:", max(model$results$Rsquared), "\n")
    
  } else if (model_type == "linear") {
    model <- caret::train(
      log_conc ~ .,
      data = train_data[, c("log_conc", feature_cols)],
      method = "lm",
      trControl = ctrl
    )
  } else if (model_type == "svm") {
    if (!requireNamespace("kernlab", quietly = TRUE)) {
      stop("Package 'kernlab' is required for SVM model. Please install it.")
    }
    model <- caret::train(
      log_conc ~ .,
      data = train_data[, c("log_conc", feature_cols)],
      method = "svmRadial",
      trControl = ctrl,
      tuneLength = 3
    )
  } else {
    stop("Unsupported model_type. Use 'random_forest', 'xgboost', 'linear', or 'svm'")
  }
  
  # Make predictions on test set
  test_pred <- predict(model, test_data[, feature_cols])
  
  # Calculate performance metrics
  rmse <- sqrt(mean((test_data$log_conc - test_pred)^2))
  r_squared <- cor(test_data$log_conc, test_pred)^2
  mae <- mean(abs(test_data$log_conc - test_pred))
  
  # Prepare proteome data for predictions
  proteome_features <- proteome_df %>%
    dplyr::mutate(
      est_mw = length * 110,
      charge_density = net_charge / length,
      hydrophobic_ratio = stringr::str_count(sequence, "[AILMFWV]") / length,
      polar_ratio = stringr::str_count(sequence, "[STNQ]") / length,
      charged_ratio = stringr::str_count(sequence, "[DEKRH]") / length,
      aromatic_ratio = stringr::str_count(sequence, "[FYW]") / length,
      small_ratio = stringr::str_count(sequence, "[AG]") / length,
      proline_ratio = stringr::str_count(sequence, "P") / length,
      cysteine_ratio = stringr::str_count(sequence, "C") / length,
      glycine_ratio = stringr::str_count(sequence, "G") / length,
      alanine_ratio = stringr::str_count(sequence, "A") / length,
      valine_ratio = stringr::str_count(sequence, "V") / length,
      leucine_ratio = stringr::str_count(sequence, "L") / length,
      isoleucine_ratio = stringr::str_count(sequence, "I") / length,
      serine_ratio = stringr::str_count(sequence, "S") / length,
      threonine_ratio = stringr::str_count(sequence, "T") / length,
      asparagine_ratio = stringr::str_count(sequence, "N") / length,
      glutamine_ratio = stringr::str_count(sequence, "Q") / length,
      aspartate_ratio = stringr::str_count(sequence, "D") / length,
      glutamate_ratio = stringr::str_count(sequence, "E") / length,
      lysine_ratio = stringr::str_count(sequence, "K") / length,
      arginine_ratio = stringr::str_count(sequence, "R") / length,
      histidine_ratio = stringr::str_count(sequence, "H") / length,
      phenylalanine_ratio = stringr::str_count(sequence, "F") / length,
      tyrosine_ratio = stringr::str_count(sequence, "Y") / length,
      tryptophan_ratio = stringr::str_count(sequence, "W") / length,
      methionine_ratio = stringr::str_count(sequence, "M") / length
    )
  
  # Handle missing values in proteome features by imputing with medians
  proteome_features_clean <- proteome_features %>%
    dplyr::mutate(across(all_of(feature_cols), ~ifelse(is.na(.), median(., na.rm = TRUE), .)))
  
  # Make predictions for all proteins in proteome
  proteome_pred <- predict(model, proteome_features_clean[, feature_cols])
  
  # Create results data frame
  predictions_df <- proteome_features_clean %>%
    dplyr::mutate(
      predicted_log_conc = proteome_pred,
      predicted_conc_pg_L = 10^predicted_log_conc - 1,  # Back-transform
      has_measured_conc = official_symbol %in% training_df$Gene
    ) %>%
    dplyr::left_join(
      training_df %>% dplyr::select(Gene, Conc_pg_L),
      by = c("official_symbol" = "Gene")
    ) %>%
    dplyr::mutate(
      measured_conc_pg_L = Conc_pg_L,
      measured_log_conc = log10(Conc_pg_L + 1),
      prediction_error = ifelse(has_measured_conc, abs(predicted_log_conc - measured_log_conc), NA)
    ) %>%
    dplyr::select(
      official_symbol, length, net_charge, pI, est_mw,
      predicted_conc_pg_L, predicted_log_conc,
      measured_conc_pg_L, measured_log_conc, has_measured_conc, prediction_error
    )
  
  # Return results
  return(list(
    model = model,
    training_data = train_data,
    test_data = test_data,
    test_predictions = test_pred,
    predictions_df = predictions_df,
    performance = list(
      rmse = rmse,
      r_squared = r_squared,
      mae = mae,
      model_type = model_type
    )
  ))
}

#' Evaluate concentration prediction model performance
#' @param model_results Output from build_concentration_predictor
#' @return List with performance plots and summary statistics
evaluate_concentration_model <- function(model_results) {
  
  # Extract data
  test_data <- model_results$test_data
  test_pred <- model_results$test_predictions
  predictions_df <- model_results$predictions_df
  performance <- model_results$performance
  
  # Create performance plots
  p1 <- ggplot(data.frame(actual = test_data$log_conc, predicted = test_pred), 
               aes(x = actual, y = predicted)) +
    geom_point(alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
    labs(title = paste("Model Performance:", performance$model_type),
         subtitle = paste("R_square =", round(performance$r_squared, 3), 
                         "RMSE =", round(performance$rmse, 3)),
         x = "Actual log10(concentration + 1)",
         y = "Predicted log10(concentration + 1)") +
    theme_bw()
  
  # Distribution of predicted vs measured concentrations
  measured_data <- predictions_df %>% filter(has_measured_conc == TRUE)
  
  p2 <- ggplot(measured_data, aes(x = measured_log_conc, y = predicted_log_conc)) +
    geom_point(alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
    labs(title = "Predicted vs Measured Concentrations",
         x = "Measured log10(concentration + 1)",
         y = "Predicted log10(concentration + 1)") +
    theme_bw()
  
  # Distribution of predicted concentrations
  p3 <- ggplot(predictions_df, aes(x = predicted_log_conc)) +
    geom_histogram(bins = 30, alpha = 0.7) +
    geom_vline(data = measured_data, aes(xintercept = measured_log_conc), 
               color = "red", alpha = 0.3) +
    labs(title = "Distribution of Predicted Concentrations",
         subtitle = "Red lines = measured concentrations",
         x = "Predicted log10(concentration + 1)",
         y = "Count") +
    theme_bw()
  
  # Feature importance (if available)
  if ("randomForest" %in% class(model_results$model$finalModel)) {
    importance_df <- data.frame(
      feature = names(model_results$model$finalModel$importance[, 1]),
      importance = model_results$model$finalModel$importance[, 1]
    ) %>%
      arrange(desc(importance)) %>%
      head(15)
    
    p4 <- ggplot(importance_df, aes(x = reorder(feature, importance), y = importance)) +
      geom_bar(stat = "identity") +
      coord_flip() +
      labs(title = "Top 15 Feature Importance",
           x = "Feature",
           y = "Importance") +
      theme_bw()
  } else {
    p4 <- NULL
  }
  
  # Summary statistics
  summary_stats <- list(
    total_proteins = nrow(predictions_df),
    measured_proteins = sum(predictions_df$has_measured_conc),
    predicted_proteins = sum(!predictions_df$has_measured_conc),
    mean_predicted_conc = mean(predictions_df$predicted_conc_pg_L, na.rm = TRUE),
    median_predicted_conc = median(predictions_df$predicted_conc_pg_L, na.rm = TRUE),
    performance_metrics = performance
  )
  
  return(list(
    plots = list(p1 = p1, p2 = p2, p3 = p3, p4 = p4),
    summary = summary_stats,
    predictions = predictions_df
  ))
}

#' Compute Hamming distance between two k-mers
#' @param kmer1 First k-mer string
#' @param kmer2 Second k-mer string
#' @return Hamming distance (number of different positions)
compute_hamming_distance <- function(kmer1, kmer2) {
  if (nchar(kmer1) != nchar(kmer2)) {
    stop("K-mers must have the same length")
  }
  sum(strsplit(kmer1, "")[[1]] != strsplit(kmer2, "")[[1]])
}

#' Compute percentage similarity between two k-mers
#' @param kmer1 First k-mer string
#' @param kmer2 Second k-mer string
#' @return Percentage similarity (0-100)
compute_similarity_percentage <- function(kmer1, kmer2) {
  if (nchar(kmer1) != nchar(kmer2)) {
    stop("K-mers must have the same length")
  }
  hamming_dist <- compute_hamming_distance(kmer1, kmer2)
  similarity <- (nchar(kmer1) - hamming_dist) / nchar(kmer1) * 100
  return(similarity)
}

#' Extract all k-mers from a protein sequence
#' @param sequence Protein sequence string
#' @param k K-mer length
#' @return Vector of k-mers
extract_kmers <- function(sequence, k) {
  if (nchar(sequence) < k) return(character(0))
  kmers <- character(nchar(sequence) - k + 1)
  for (i in 1:(nchar(sequence) - k + 1)) {
    kmers[i] <- substr(sequence, i, i + k - 1)
  }
  return(kmers)
}

#' Find unique k-mers across the proteome
#' @param proteome_df Data frame with protein sequences
#' @param k K-mer length
#' @param min_occurrences Minimum number of occurrences to consider (default 1)
#' @return Data frame with unique k-mers and their properties
find_unique_kmers <- function(proteome_df, k = 10, min_occurrences = 1) {
  
  cat("Extracting k-mers from", nrow(proteome_df), "proteins...\n")
  
  # Extract all k-mers from all proteins
  all_kmers <- list()
  protein_info <- list()
  
  for (i in 1:nrow(proteome_df)) {
    if (i %% 1000 == 0) cat("Processing protein", i, "of", nrow(proteome_df), "\n")
    
    seq <- proteome_df$sequence[i]
    if (nchar(seq) >= k) {
      kmers <- extract_kmers(seq, k)
      all_kmers[[i]] <- kmers
      protein_info[[i]] <- rep(i, length(kmers))
    } else {
      all_kmers[[i]] <- character(0)
      protein_info[[i]] <- integer(0)
    }
  }
  
  # Flatten lists
  all_kmers_flat <- unlist(all_kmers)
  protein_info_flat <- unlist(protein_info)
  
  cat("Total k-mers extracted:", length(all_kmers_flat), "\n")
  
  # Count occurrences
  kmer_counts <- table(all_kmers_flat)
  unique_kmers <- names(kmer_counts[kmer_counts >= min_occurrences])
  
  cat("Unique k-mers with >= ", min_occurrences, " occurrences:", length(unique_kmers), "\n")
  
  # Create results data frame
  results <- data.frame(
    kmer = unique_kmers,
    occurrences = as.numeric(kmer_counts[unique_kmers]),
    stringsAsFactors = FALSE
  )
  
  # Add protein information for each k-mer
  kmer_proteins <- list()
  for (kmer in unique_kmers) {
    protein_indices <- protein_info_flat[all_kmers_flat == kmer]
    kmer_proteins[[kmer]] <- unique(protein_indices)
  }
  
  results$n_proteins <- sapply(kmer_proteins, length)
  results$protein_indices <- kmer_proteins
  
  # Calculate uniqueness score (inverse of occurrences)
  results$uniqueness_score <- 1 / results$occurrences
  
  # Sort by uniqueness (most unique first)
  results <- results[order(results$uniqueness_score, decreasing = TRUE), ]
  
  return(results)
}

#' Compute pairwise similarity matrix for k-mers
#' @param unique_kmers Vector of unique k-mers
#' @param max_distance Maximum Hamming distance to compute (for efficiency)
#' @return Matrix of similarity percentages
compute_kmer_similarity_matrix <- function(unique_kmers, max_distance = 3) {
  n <- length(unique_kmers)
  cat("Computing similarity matrix for", n, "k-mers...\n")
  
  # Initialize matrix
  similarity_matrix <- matrix(0, n, n)
  rownames(similarity_matrix) <- unique_kmers
  colnames(similarity_matrix) <- unique_kmers
  
  # Compute similarities (only for close k-mers to save time)
  for (i in 1:(n-1)) {
    if (i %% 100 == 0) cat("Processing k-mer", i, "of", n, "\n")
    
    for (j in (i+1):n) {
      hamming_dist <- compute_hamming_distance(unique_kmers[i], unique_kmers[j])
      
      # Only compute similarity if within max_distance
      if (hamming_dist <= max_distance) {
        similarity <- compute_similarity_percentage(unique_kmers[i], unique_kmers[j])
        similarity_matrix[i, j] <- similarity
        similarity_matrix[j, i] <- similarity
      }
    }
  }
  
  # Set diagonal to 100% (self-similarity)
  diag(similarity_matrix) <- 100
  
  return(similarity_matrix)
}

#' Analyze k-mer properties in relation to protein characteristics
#' @param unique_kmers_df Data frame from find_unique_kmers
#' @param proteome_df Full proteome data frame
#' @param k K-mer length
#' @return Enhanced data frame with protein property analysis
analyze_kmer_properties <- function(unique_kmers_df, proteome_df, k = 10) {
  
  cat("Analyzing k-mer properties...\n")
  
  # Initialize results
  results <- unique_kmers_df
  
  # Add protein property columns
  results$avg_length <- NA
  results$avg_charge <- NA
  results$avg_pi <- NA
  results$protein_classes <- list()
  results$cellular_locations <- list()
  results$domain_composition <- list()
  results$avg_concentration <- NA
  
  # Analyze each k-mer
  for (i in 1:nrow(results)) {
    if (i %% 1000 == 0) cat("Analyzing k-mer", i, "of", nrow(results), "\n")
    
    protein_indices <- results$protein_indices[[i]]
    proteins <- proteome_df[protein_indices, ]
    
    # Basic properties
    results$avg_length[i] <- mean(proteins$length, na.rm = TRUE)
    results$avg_charge[i] <- mean(proteins$net_charge, na.rm = TRUE)
    results$avg_pi[i] <- mean(proteins$pI, na.rm = TRUE)
    
    # Protein classes
    if ("protein_class" %in% colnames(proteins)) {
      classes <- unique(proteins$protein_class[!is.na(proteins$protein_class)])
      results$protein_classes[[i]] <- classes
    }
    
    # Cellular locations (if available)
    if ("cellular_location" %in% colnames(proteins)) {
      locations <- unique(proteins$cellular_location[!is.na(proteins$cellular_location)])
      results$cellular_locations[[i]] <- locations
    }
    
    # Domain composition (if available)
    if ("pfam" %in% colnames(proteins)) {
      domains <- unique(proteins$pfam[!is.na(proteins$pfam)])
      results$domain_composition[[i]] <- domains
    }
    
    # Concentration (if available from predictions)
    if ("predicted_conc_pg_L" %in% colnames(proteins)) {
      results$avg_concentration[i] <- mean(proteins$predicted_conc_pg_L, na.rm = TRUE)
    }
  }
  
  # Add summary statistics
  results$n_protein_classes <- sapply(results$protein_classes, length)
  results$n_cellular_locations <- sapply(results$cellular_locations, length)
  results$n_domains <- sapply(results$domain_composition, length)
  
  return(results)
}

#' Find optimal k-mer length for protein differentiation
#' @param proteome_df Full proteome data frame
#' @param k_range Range of k values to test
#' @param sample_size Number of proteins to sample for testing (for efficiency)
#' @return Data frame with uniqueness metrics for each k
find_optimal_k_length <- function(proteome_df, k_range = 5:15, sample_size = 1000) {
  
  cat("Finding optimal k-mer length for protein differentiation...\n")
  
  # Sample proteins for efficiency
  if (nrow(proteome_df) > sample_size) {
    set.seed(123)
    sampled_proteins <- proteome_df[sample(nrow(proteome_df), sample_size), ]
  } else {
    sampled_proteins <- proteome_df
  }
  
  results <- data.frame(
    k = k_range,
    total_kmers = NA,
    unique_kmers = NA,
    uniqueness_ratio = NA,
    avg_occurrences = NA,
    singleton_ratio = NA
  )
  
  for (k in k_range) {
    cat("Testing k =", k, "\n")
    
    # Extract k-mers
    all_kmers <- unlist(lapply(sampled_proteins$sequence, function(seq) {
      if (nchar(seq) >= k) extract_kmers(seq, k) else character(0)
    }))
    
    # Calculate metrics
    total_kmers <- length(all_kmers)
    kmer_counts <- table(all_kmers)
    unique_kmers <- length(kmer_counts)
    singletons <- sum(kmer_counts == 1)
    
    results$total_kmers[results$k == k] <- total_kmers
    results$unique_kmers[results$k == k] <- unique_kmers
    results$uniqueness_ratio[results$k == k] <- unique_kmers / total_kmers
    results$avg_occurrences[results$k == k] <- total_kmers / unique_kmers
    results$singleton_ratio[results$k == k] <- singletons / unique_kmers
  }
  
  return(results)
}

#' Comprehensive k-mer analysis for protein differentiation
#' @param proteome_df Full proteome data frame
#' @param k K-mer length to analyze
#' @param min_occurrences Minimum occurrences for k-mers
#' @param max_similarity_distance Maximum Hamming distance for similarity analysis
#' @return List with comprehensive k-mer analysis results
comprehensive_kmer_analysis <- function(proteome_df, k = 10, min_occurrences = 1, max_similarity_distance = 3) {
  
  cat("Starting comprehensive k-mer analysis...\n")
  
  # Step 1: Find unique k-mers
  unique_kmers <- find_unique_kmers(proteome_df, k, min_occurrences)
  
  # Step 2: Analyze k-mer properties
  kmer_properties <- analyze_kmer_properties(unique_kmers, proteome_df, k)
  
  # Step 3: Compute similarity matrix (for top k-mers to save time)
  top_kmers <- head(unique_kmers$kmer, min(1000, nrow(unique_kmers)))
  similarity_matrix <- compute_kmer_similarity_matrix(top_kmers, max_similarity_distance)
  
  # Step 4: Find optimal k length
  optimal_k <- find_optimal_k_length(proteome_df, k_range = 5:15)
  
  # Step 5: Generate summary statistics
  summary_stats <- list(
    total_proteins = nrow(proteome_df),
    k_mer_length = k,
    total_unique_kmers = nrow(unique_kmers),
    singleton_kmers = sum(unique_kmers$occurrences == 1),
    avg_occurrences = mean(unique_kmers$occurrences),
    median_occurrences = median(unique_kmers$occurrences),
    most_unique_kmer = unique_kmers$kmer[1],
    most_common_kmer = unique_kmers$kmer[which.max(unique_kmers$occurrences)]
  )
  
  return(list(
    unique_kmers = unique_kmers,
    kmer_properties = kmer_properties,
    similarity_matrix = similarity_matrix,
    optimal_k_analysis = optimal_k,
    summary = summary_stats
  ))
}

#' Visualize k-mer analysis results
#' @param kmer_analysis_results Output from comprehensive_kmer_analysis
#' @return List of ggplot objects for visualization
visualize_kmer_analysis <- function(kmer_analysis_results) {
  
  # Extract data
  unique_kmers <- kmer_analysis_results$unique_kmers
  kmer_properties <- kmer_analysis_results$kmer_properties
  optimal_k <- kmer_analysis_results$optimal_k_analysis
  
  # Plot 1: K-mer occurrence distribution
  p1 <- ggplot(unique_kmers, aes(x = occurrences)) +
    geom_histogram(bins = 50, alpha = 0.7, fill = "steelblue") +
    scale_x_log10() +
    labs(title = "Distribution of K-mer Occurrences",
         subtitle = paste("K =", kmer_analysis_results$summary$k_mer_length),
         x = "Number of Occurrences (log scale)",
         y = "Count") +
    theme_bw()
  
  # Plot 2: Optimal k-length analysis
  p2 <- ggplot(optimal_k, aes(x = k)) +
    geom_line(aes(y = uniqueness_ratio), color = "blue", size = 1) +
    geom_point(aes(y = uniqueness_ratio), color = "blue", size = 2) +
    geom_line(aes(y = singleton_ratio), color = "red", size = 1) +
    geom_point(aes(y = singleton_ratio), color = "red", size = 2) +
    labs(title = "Optimal K-mer Length Analysis",
         x = "K-mer Length",
         y = "Ratio",
         color = "Metric") +
    scale_color_manual(values = c("blue", "red"), 
                      labels = c("Uniqueness Ratio", "Singleton Ratio")) +
    theme_bw()
  
  # Plot 3: K-mer properties vs uniqueness
  p3 <- ggplot(kmer_properties, aes(x = uniqueness_score, y = avg_length)) +
    geom_point(alpha = 0.6, color = "darkgreen") +
    geom_smooth(method = "loess", color = "red") +
    labs(title = "K-mer Uniqueness vs Protein Length",
         x = "Uniqueness Score (1/occurrences)",
         y = "Average Protein Length") +
    theme_bw()
  
  # Plot 4: K-mer properties vs charge
  p4 <- ggplot(kmer_properties, aes(x = uniqueness_score, y = avg_charge)) +
    geom_point(alpha = 0.6, color = "purple") +
    geom_smooth(method = "loess", color = "red") +
    labs(title = "K-mer Uniqueness vs Protein Charge",
         x = "Uniqueness Score (1/occurrences)",
         y = "Average Protein Charge") +
    theme_bw()
  
  # Plot 5: Top unique k-mers
  top_kmers <- head(kmer_properties, 20)
  p5 <- ggplot(top_kmers, aes(x = reorder(kmer, uniqueness_score), y = uniqueness_score)) +
    geom_bar(stat = "identity", fill = "orange") +
    coord_flip() +
    labs(title = "Top 20 Most Unique K-mers",
         x = "K-mer Sequence",
         y = "Uniqueness Score") +
    theme_bw() +
    theme(axis.text.y = element_text(family = "mono"))
  
  return(list(
    occurrence_dist = p1,
    optimal_k_analysis = p2,
    uniqueness_vs_length = p3,
    uniqueness_vs_charge = p4,
    top_unique_kmers = p5
  ))
}

#' Generate technology development recommendations from k-mer analysis
#' @param kmer_analysis_results Output from comprehensive_kmer_analysis
#' @param proteome_df Full proteome data frame
#' @return List with technology recommendations and insights
generate_technology_recommendations <- function(kmer_analysis_results, proteome_df) {
  
  unique_kmers <- kmer_analysis_results$unique_kmers
  kmer_properties <- kmer_analysis_results$kmer_properties
  optimal_k <- kmer_analysis_results$optimal_k_analysis
  
  # Find optimal k length
  optimal_k_length <- optimal_k$k[which.max(optimal_k$uniqueness_ratio)]
  
  # Analyze top unique k-mers
  top_unique <- head(kmer_properties, 100)
  
  # Calculate technology metrics
  tech_metrics <- list(
    optimal_k_length = optimal_k_length,
    total_unique_kmers = nrow(unique_kmers),
    singleton_kmers = sum(unique_kmers$occurrences == 1),
    uniqueness_ratio = max(optimal_k$uniqueness_ratio),
    avg_proteins_per_kmer = mean(unique_kmers$n_proteins),
    coverage_efficiency = nrow(unique_kmers) / sum(unique_kmers$occurrences)
  )
  
  # Analyze k-mer characteristics for technology design
  kmer_characteristics <- list(
    avg_length_proteins_with_unique_kmers = mean(top_unique$avg_length, na.rm = TRUE),
    avg_charge_proteins_with_unique_kmers = mean(top_unique$avg_charge, na.rm = TRUE),
    avg_pi_proteins_with_unique_kmers = mean(top_unique$avg_pi, na.rm = TRUE),
    most_common_protein_classes = table(unlist(top_unique$protein_classes)),
    most_common_cellular_locations = table(unlist(top_unique$cellular_locations))
  )
  
  # Generate recommendations
  recommendations <- list(
    k_length = paste("Recommended k-mer length:", optimal_k_length, "amino acids"),
    window_size = paste("Optimal detection window:", optimal_k_length * 3.6, "Å (assuming 3.6Å per AA)"),
    sensitivity = paste("Expected unique detection capability:", round(tech_metrics$uniqueness_ratio * 100, 1), "%"),
    coverage = paste("Total unique k-mers available:", format(tech_metrics$total_unique_kmers, big.mark = ",")),
    singletons = paste("Singleton k-mers (highest specificity):", format(tech_metrics$singleton_kmers, big.mark = ","))
  )
  
  # Technology design insights
  design_insights <- list(
    detection_window = optimal_k_length * 3.6,  # Angstroms
    min_resolution_needed = optimal_k_length * 3.6 / 10,  # Assuming 10% resolution
    charge_sensitivity_range = range(top_unique$avg_charge, na.rm = TRUE),
    pi_sensitivity_range = range(top_unique$avg_pi, na.rm = TRUE),
    length_sensitivity_range = range(top_unique$avg_length, na.rm = TRUE)
  )
  
  return(list(
    technology_metrics = tech_metrics,
    kmer_characteristics = kmer_characteristics,
    recommendations = recommendations,
    design_insights = design_insights,
    top_unique_kmers = top_unique
  ))
}

#' Export k-mer analysis results for technology development
#' @param kmer_analysis_results Output from comprehensive_kmer_analysis
#' @param tech_recommendations Output from generate_technology_recommendations
#' @param output_dir Directory to save results
#' @return List of saved file paths
export_kmer_analysis <- function(kmer_analysis_results, tech_recommendations, output_dir = "results") {
  
  # Create output directory
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Save unique k-mers
  unique_kmers_file <- file.path(output_dir, "unique_kmers.csv")
  write.csv(kmer_analysis_results$unique_kmers, unique_kmers_file, row.names = FALSE)
  
  # Save k-mer properties
  properties_file <- file.path(output_dir, "kmer_properties.csv")
  # Convert list columns to strings for CSV export
  properties_export <- kmer_analysis_results$kmer_properties
  properties_export$protein_classes <- sapply(properties_export$protein_classes, paste, collapse = ";")
  properties_export$cellular_locations <- sapply(properties_export$cellular_locations, paste, collapse = ";")
  properties_export$domain_composition <- sapply(properties_export$domain_composition, paste, collapse = ";")
  write.csv(properties_export, properties_file, row.names = FALSE)
  
  # Save optimal k analysis
  optimal_k_file <- file.path(output_dir, "optimal_k_analysis.csv")
  write.csv(kmer_analysis_results$optimal_k_analysis, optimal_k_file, row.names = FALSE)
  
  # Save technology recommendations
  tech_file <- file.path(output_dir, "technology_recommendations.txt")
  tech_text <- c(
    "=== K-MER ANALYSIS TECHNOLOGY RECOMMENDATIONS ===",
    "",
    "RECOMMENDATIONS:",
    paste("1.", tech_recommendations$recommendations$k_length),
    paste("2.", tech_recommendations$recommendations$window_size),
    paste("3.", tech_recommendations$recommendations$sensitivity),
    paste("4.", tech_recommendations$recommendations$coverage),
    paste("5.", tech_recommendations$recommendations$singletons),
    "",
    "TECHNOLOGY DESIGN INSIGHTS:",
    paste("Detection window size:", round(tech_recommendations$design_insights$detection_window, 1), "Å"),
    paste("Minimum resolution needed:", round(tech_recommendations$design_insights$min_resolution_needed, 1), "Å"),
    paste("Charge sensitivity range:", paste(round(tech_recommendations$design_insights$charge_sensitivity_range, 1), collapse = " to ")),
    paste("pI sensitivity range:", paste(round(tech_recommendations$design_insights$pi_sensitivity_range, 1), collapse = " to ")),
    paste("Length sensitivity range:", paste(round(tech_recommendations$design_insights$length_sensitivity_range, 0), collapse = " to "), "amino acids")
  )
  writeLines(tech_text, tech_file)
  
  # Save summary statistics
  summary_file <- file.path(output_dir, "kmer_analysis_summary.txt")
  summary_text <- c(
    "=== K-MER ANALYSIS SUMMARY ===",
    "",
    paste("Total proteins analyzed:", kmer_analysis_results$summary$total_proteins),
    paste("K-mer length used:", kmer_analysis_results$summary$k_mer_length),
    paste("Total unique k-mers:", format(kmer_analysis_results$summary$total_unique_kmers, big.mark = ",")),
    paste("Singleton k-mers:", format(kmer_analysis_results$summary$singleton_kmers, big.mark = ",")),
    paste("Average occurrences per k-mer:", round(kmer_analysis_results$summary$avg_occurrences, 2)),
    paste("Median occurrences per k-mer:", kmer_analysis_results$summary$median_occurrences),
    "",
    "MOST UNIQUE K-MER:",
    kmer_analysis_results$summary$most_unique_kmer,
    "",
    "MOST COMMON K-MER:",
    kmer_analysis_results$summary$most_common_kmer
  )
  writeLines(summary_text, summary_file)
  
  return(list(
    unique_kmers = unique_kmers_file,
    kmer_properties = properties_file,
    optimal_k_analysis = optimal_k_file,
    technology_recommendations = tech_file,
    summary = summary_file
  ))
}

##########################
#
# Main analysis
#
##########################

protein_file <- "~/projects/fl110_proteome_analyses/data/blood_ms_concentration.xlsx"
df <- read_protein_conc(protein_file)

# molecular weight estimation
df_mw <- df %>% 
  dplyr::left_join(., df_proteome, by = c("Gene" = "official_symbol")) %>% 
  dplyr::select(-external_gene_name, -pfam, -Clan_ID, -Clan_Name, -Pfam_Name, -Description, -protein_class, -uniprot_id) %>% 
  dplyr::distinct() %>% 
  dplyr::mutate(est_mw = length * 110)

# Calculate molecules per sample using actual MWs
# (use MW from BioMart if available, otherwise fallback to avg_MW)
df_mw <- calc_molecules_per_sample(df = df_mw, loading_volume_L = 0.0001) %>% 
  dplyr::mutate(probability_per_sample = molecules_per_sample / sum(molecules_per_sample))



# All proteins
cat("\n--- All proteins ---\n")
cat("Total proteins:", nrow(df_mw), "\n")
cat("Total molecules in loaded volume:", sum(df_mw$molecules_per_sample), "\n")
reads_needed <- coupon_collector_reads(df_mw$molecules_per_sample)
cat("Expected reads to see every protein at least once:", signif(reads_needed, 3), "\n")
reads_40M <- expected_coverage(df_mw$molecules_per_sample, 4e7)
cat("Expected coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M), "\n")



# coverage as reads decrease
inc_reads <- seq(1000000, 1000000000, by = 1000000)
read_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(inc_reads)) {
  
  x <- expected_coverage(molecules = df_mw$molecules_per_sample, N_reads = inc_reads[i]) 
  read_coverage[[i]] <- tibble(number_reads = inc_reads[i],
                               coverage = x)
  
}
read_coverage <- do.call(what = rbind, args = read_coverage)

p1 <- read_coverage %>% 
  ggplot(aes(x = number_reads / 1000000, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of Reads (in millions)", y = "Coverage") + 
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))
# ggsave(plot = p1, filename = paste0("figures/", Sys.Date(), "_read-v-coverage.png"), device = "png", width = 11, height = 8)


# coverage as we deplete
inc_reads <- 40000000
dep_range <- seq(1, 500)
deplete_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(dep_range)) {
  
  y <- remove_top_abundant(df = df_mw, top = dep_range[i], depletion_fraction = 1)
  x <- expected_coverage(molecules = y$molecules_per_sample, N_reads = inc_reads) 
  deplete_coverage[[i]] <- tibble(top_depleted = dep_range[i],
                               coverage = x)
  
}
deplete_coverage <- do.call(what = rbind, args = deplete_coverage)

p1 <- deplete_coverage %>% 
  ggplot(aes(x = top_depleted, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of depleted proteins", y = "Coverage") + 
  geom_vline(xintercept = 12, color = "black", lty = 3, lwd = 1) +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))


# coverage as we deplete, with imperfect depletion
inc_reads <- 40000000
dep_range <- seq(1, 500)
incdeplete_coverage <- vector(mode = "list", length = length(inc_reads))
for(i in seq_along(dep_range)) {
  
  y <- remove_top_abundant(df = df_mw, top = dep_range[i], depletion_fraction = 0.9)
  x <- expected_coverage(molecules = y$molecules_per_sample, N_reads = inc_reads) 
  incdeplete_coverage[[i]] <- tibble(top_depleted = dep_range[i],
                                  coverage = x)
  
}
incdeplete_coverage <- do.call(what = rbind, args = incdeplete_coverage)

p2 <- incdeplete_coverage %>% 
  ggplot(aes(x = top_depleted, y = coverage)) + 
  geom_point(size = 2, shape = 21, color = "black", fill = "salmon") + 
  labs(x = "Number of depleted proteins", y = "Coverage", title = "Imperfect depletion (90%)") + 
  geom_vline(xintercept = 12, color = "black", lty = 3, lwd = 1) +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 16))

p3 <- p1 + p2
# ggsave(plot = p3, filename = paste0("figures/", Sys.Date(), "_protein-depletion.png"), device = "png", width = 11, height = 8)




# predict concentration for unseen proteins
xxx <- build_concentration_predictor(training_df = df, proteome_df = df_proteome, model_type = "xgboost")
xxx_eval <- evaluate_concentration_model(model_results = xxx)


# re-do the coverage analyses now with predicted concentrations.

# for the proteins in our dataset, check how many are secreted vs not. use these proportions to add on more proteins to exemplify approach
pred_data <- xxx$predictions_df %>% dplyr::filter(has_measured_conc)

sec_genes <- pred_data %>% 
  dplyr::inner_join(., hpa_data, by = c("official_symbol" = "gene")) %>%
  dplyr::filter(predicted_secreted == 1) %>% 
  dplyr::distinct(official_symbol)

intra_genes <- pred_data %>% 
  dplyr::inner_join(., hpa_data, by = c("official_symbol" = "gene")) %>%
  dplyr::filter(predicted_secreted == 0) %>% 
  dplyr::distinct(official_symbol)

perc_sec <- dim(sec_genes)[1] / 3988
perc_intra <- dim(intra_genes)[1] / 3988

unseen <- xxx$predictions_df %>% 
  dplyr::filter(., !has_measured_conc)

# Print proportions for reference
cat("Proportion of secreted proteins in measured data:", round(perc_sec, 3), "\n")
cat("Proportion of intracellular proteins in measured data:", round(perc_intra, 3), "\n")
cat("Number of unseen proteins available:", nrow(unseen), "\n")

# Create comprehensive dataset by sampling additional proteins from unseen proteome
# Target total size: 10,000 proteins (or adjust as needed)
target_total <- 15000
current_measured <- nrow(pred_data)
additional_needed <- target_total - current_measured

if (additional_needed > 0) {
  cat("Adding", additional_needed, "additional proteins from unseen proteome...\n")
  
  # Calculate how many secreted vs intracellular to add
  additional_secreted <- round(additional_needed * perc_sec)
  additional_intra <- additional_needed - additional_secreted
  
  cat("Adding", additional_secreted, "secreted and", additional_intra, "intracellular proteins\n")
  
  # Sample secreted proteins from unseen
  unseen_secreted <- unseen %>%
    dplyr::inner_join(., hpa_data, by = c("official_symbol" = "gene")) %>%
    dplyr::filter(predicted_secreted == 1) %>%
    dplyr::distinct(official_symbol, .keep_all = TRUE)
  
  # Sample intracellular proteins from unseen
  unseen_intra <- unseen %>%
    dplyr::inner_join(., hpa_data, by = c("official_symbol" = "gene")) %>%
    dplyr::filter(predicted_secreted == 0) %>%
    dplyr::distinct(official_symbol, .keep_all = TRUE)
  
  # Random sampling with set seed for reproducibility
  set.seed(123)
  
  if (nrow(unseen_secreted) >= additional_secreted) {
    sampled_secreted <- unseen_secreted %>% 
      dplyr::sample_n(additional_secreted)
  } else {
    cat("Warning: Only", nrow(unseen_secreted), "secreted proteins available, using all\n")
    sampled_secreted <- unseen_secreted
  }
  
  if (nrow(unseen_intra) >= additional_intra) {
    sampled_intra <- unseen_intra %>% 
      dplyr::sample_n(additional_intra)
  } else {
    cat("Warning: Only", nrow(unseen_intra), "intracellular proteins available, using all\n")
    sampled_intra <- unseen_intra
  }
  
  # Combine measured and sampled proteins
  comprehensive_data <- dplyr::bind_rows(
    pred_data %>% dplyr::mutate(source = "measured"),
    sampled_secreted %>% dplyr::mutate(source = "sampled_secreted"),
    sampled_intra %>% dplyr::mutate(source = "sampled_intra")
  )
  
} else {
  cat("No additional proteins needed, using measured data only\n")
  comprehensive_data <- pred_data %>% dplyr::mutate(source = "measured")
}

cat("Comprehensive dataset size:", nrow(comprehensive_data), "proteins\n")

# Calculate molecules per sample for the comprehensive dataset
# Use predicted concentrations for sampled proteins, measured for measured proteins
comprehensive_data <- comprehensive_data %>%
  dplyr::mutate(
    # Use measured concentration if available, otherwise predicted
    Conc_pg_L = dplyr::coalesce(measured_conc_pg_L, predicted_conc_pg_L),
    # Calculate molecular weight
    est_mw = length * 110
  ) %>%
  # Calculate molecules per sample
  calc_molecules_per_sample(loading_volume_L = 0.0001) %>%
  # Add probability per sample
  dplyr::mutate(probability_per_sample = molecules_per_sample / sum(molecules_per_sample))

# Summary statistics for comprehensive dataset
cat("\n--- Comprehensive Dataset Analysis ---\n")
cat("Total proteins:", nrow(comprehensive_data), "\n")
cat("Measured proteins:", sum(comprehensive_data$source == "measured"), "\n")
cat("Sampled secreted proteins:", sum(comprehensive_data$source == "sampled_secreted"), "\n")
cat("Sampled intracellular proteins:", sum(comprehensive_data$source == "sampled_intra"), "\n")
cat("Total molecules in loaded volume:", signif(sum(comprehensive_data$molecules_per_sample), 3), "\n")

# Calculate reads needed for comprehensive dataset
reads_needed_comprehensive <- coupon_collector_reads(comprehensive_data$molecules_per_sample)
cat("Expected reads to see every protein at least once:", signif(reads_needed_comprehensive, 3), "\n")

# Calculate coverage with 40M reads
reads_40M_comprehensive <- expected_coverage(comprehensive_data$molecules_per_sample, 4e7)
cat("Expected coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M_comprehensive), "\n")

# Compare with original measured data
cat("\n--- Comparison with Original Measured Data ---\n")
cat("Original measured proteins:", nrow(df_mw), "\n")
cat("Original reads needed:", signif(reads_needed, 3), "\n")
cat("Original coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M), "\n")
cat("Improvement in reads needed:", signif(reads_needed_comprehensive - reads_needed, 3), "\n")
cat("Improvement in coverage:", sprintf("%.2f%%", 100 * (reads_40M_comprehensive - reads_40M)), "\n")

# Create visualization comparing original vs comprehensive
comparison_data <- dplyr::bind_rows(
  data.frame(
    dataset = "Original Measured",
    n_proteins = nrow(df_mw),
    reads_needed = reads_needed,
    coverage_40M = reads_40M,
    stringsAsFactors = FALSE
  ),
  data.frame(
    dataset = "Comprehensive",
    n_proteins = nrow(comprehensive_data),
    reads_needed = reads_needed_comprehensive,
    coverage_40M = reads_40M_comprehensive,
    stringsAsFactors = FALSE
  )
)

# Plot comparison
p_comparison <- ggplot2::ggplot(comparison_data, ggplot2::aes(x = dataset, y = reads_needed)) +
  ggplot2::geom_bar(stat = "identity", fill = c("lightblue", "darkblue"), alpha = 0.7) +
  ggplot2::labs(
    title = "Reads Needed: Original vs Comprehensive Dataset",
    subtitle = paste("Comprehensive dataset includes", nrow(comprehensive_data), "proteins"),
    x = "Dataset",
    y = "Expected Reads Needed"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text = ggplot2::element_text(size = 12),
                 axis.title = ggplot2::element_text(size = 14))

# Coverage curve for comprehensive dataset
inc_reads_comprehensive <- seq(1000000, 1000000000, by = 1000000)
read_coverage_comprehensive <- vector(mode = "list", length = length(inc_reads_comprehensive))

for(i in seq_along(inc_reads_comprehensive)) {
  x <- expected_coverage(molecules = comprehensive_data$molecules_per_sample, N_reads = inc_reads_comprehensive[i]) 
  read_coverage_comprehensive[[i]] <- tibble::tibble(
    number_reads = inc_reads_comprehensive[i],
    coverage = x,
    dataset = "Comprehensive"
  )
}

read_coverage_comprehensive <- do.call(what = rbind, args = read_coverage_comprehensive)

# Combine with original coverage data
read_coverage$dataset <- "Original Measured"
combined_coverage <- dplyr::bind_rows(read_coverage, read_coverage_comprehensive)

# Plot combined coverage curves
p_coverage_comparison <- ggplot2::ggplot(combined_coverage, ggplot2::aes(x = number_reads / 1000000, y = coverage, color = dataset)) +
  ggplot2::geom_line(size = 1.5) +
  ggplot2::geom_point(size = 2) +
  ggplot2::labs(
    title = "Coverage Comparison: Original vs Comprehensive Dataset",
    x = "Number of Reads (millions)",
    y = "Expected Coverage",
    color = "Dataset"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text = ggplot2::element_text(size = 12),
                 axis.title = ggplot2::element_text(size = 14),
                 legend.position = "bottom")

# Print summary
cat("\n--- Summary ---\n")
cat("The comprehensive dataset provides a more realistic estimate of nanopore sequencing requirements\n")
cat("by including both measured blood proteins and additional proteins sampled from the human proteome.\n")
cat("This approach accounts for the full diversity of proteins that might be present in a sample.\n")

# Save comprehensive dataset for further analysis
write.csv(comprehensive_data, "comprehensive_proteome_dataset.csv", row.names = FALSE)
cat("Comprehensive dataset saved to: comprehensive_proteome_dataset.csv\n")



##### KMER ANALYSES ####
# Run comprehensive k-mer analysis
kmer_results <- comprehensive_kmer_analysis(
  proteome_df = df_proteome,
  k = 5,  # Start with 10-mers
  min_occurrences = 1,
  max_similarity_distance = 3
)

# Generate technology recommendations
tech_recommendations <- generate_technology_recommendations(kmer_results, df_proteome)

# Create visualizations
kmer_plots <- visualize_kmer_analysis(kmer_results)

# Export results
export_files <- export_kmer_analysis(kmer_results, tech_recommendations, "results")





##### PAUSE HERE #####

# Simulate what you have not seen
#
#
# observed_df: your blood/MS data, must have Gene, molecules_per_sample, length, est_mw, etc.
# unseen_df: your reference proteome minus observed, with Gene, length, est_mw, etc.

# min_abundance <- min(df_mw$molecules_per_sample, na.rm = TRUE)

# allprots_df <- df_proteome %>% dplyr::select(., official_symbol, sequence, length, net_charge, pI) %>% dplyr::distinct()

# allprots_df <- allprots_df %>% 
#   dplyr::left_join(., df_mw, by = c("official_symbol" = "Gene")) %>% 
#   dplyr::select(., official_symbol, sequence = sequence.x, length = length.x, net_charge = net_charge.x, pI = pI.x, Conc_pg_L) %>% 
#   dplyr::distinct()

# allprots_df <- allprots_df %>% 
#   dplyr::mutate(origin = case_when(!is.na(Conc_pg_L) ~ "blood", TRUE ~ "unseen")) %>% 
#   dplyr::mutate(Conc_pg_L = replace(Conc_pg_L, is.na(Conc_pg_L), min_abundance)) %>% 
#   dplyr::mutate(est_mw = length * 110)

# allprots_df <- calc_molecules_per_sample(df = allprots_df, loading_volume_L = 0.0001)

# xxx <- simulate_detection_with_source(all_df = allprots_df, N_reads = 40000)






##### OLD CODE #####
# After depleting top 5%
#df_depleted <- remove_top_abundant(df, 0.05)
#cat("\n--- After depleting top 5% most abundant proteins ---\n")
#cat("Total proteins:", nrow(df_depleted), "\n")
#cat("Total molecules in loaded volume:", sum(df_depleted$molecules_per_sample), "\n")
#reads_needed_depleted <- coupon_collector_reads(df_depleted$molecules_per_sample)
#cat("Expected reads to see every protein at least once:", signif(reads_needed_depleted, 3), "\n")
#reads_40M_depleted <- expected_coverage(df_depleted$molecules_per_sample, 4e7)
#cat("Expected coverage with 40M reads:", sprintf("%.2f%%", 100 * reads_40M_depleted), "\n")

# Export results as a list for further use if sourced
#nanopore_coverage_results <- list(
#  all = list(
#    n_proteins = nrow(df),
#    total_molecules = sum(df$molecules_per_sample),
#    reads_needed = reads_needed,
#    coverage_40M = reads_40M
#  ),
#  depleted = list(
#    n_proteins = nrow(df_depleted),
#    total_molecules = sum(df_depleted$molecules_per_sample),
#    reads_needed = reads_needed_depleted,
#    coverage_40M = reads_40M_depleted
#  )
#)

# Minimal test function for UniProt API with a single Ensembl gene ID
# uniprot_api_test <- function(ensg_id = "ENSG00000139618") {
#   base_url <- "https://rest.uniprot.org/uniprotkb/search"
#   query <- ensg_id
#   fields <- "accession,gene_names,mass"
#   url <- paste0(base_url, "?query=", URLencode(query), "&fields=", fields, "&format=json&size=1")
#   cat("Testing UniProt API with URL:\n", url, "\n")
#   resp <- httr::GET(url)
#   cat("Status code:", httr::status_code(resp), "\n")
#   cat("Content:\n")
#   print(httr::content(resp, as = "text"))
# } 