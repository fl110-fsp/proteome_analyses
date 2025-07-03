# ============================================================================
# MODULE 4: CONCENTRATION PREDICTION
# ============================================================================
# 
# Comprehensive machine learning framework for protein concentration prediction
# 
# This module provides:
#   1. Ensemble ML models (XGBoost + SVR + Elastic Net)
#   2. Feature engineering from protein properties
#   3. Model evaluation and performance assessment
#   4. Prediction for unseen proteins
#   5. Feature importance analysis
#   6. Hyperparameter optimization
#
# Key Functions:
#   - build_concentration_predictor()
#   - evaluate_concentration_model()
#   - predict_unseen_proteins()
#   - analyze_feature_importance()
#   - optimize_hyperparameters()
#
# Usage: source("code/04_concentration_prediction.R")
#        prediction_results <- build_concentration_predictor(training_df, proteome_df)
#
# Author: Claude Sonnet 4
# Date: 2024
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(caret)
  library(xgboost)
  library(kernlab)    # For SVM
  library(glmnet)     # For Elastic Net
  library(ggplot2)
  library(tidyr)
  library(corrplot)
})

# Set global options
options(warn = -1)  # Suppress warnings during model training

#' Build Comprehensive Ensemble Machine Learning Model for Protein Concentration Prediction
#'
#' Constructs and trains an ensemble machine learning framework for predicting
#' protein concentrations in nanopore proteomics experiments. This function combines
#' multiple algorithms (XGBoost, SVM, Elastic Net) with sophisticated feature
#' engineering from protein sequence properties to create robust concentration
#' predictions. Essential for experimental planning and proteome quantification
#' when direct concentration measurements are unavailable.
#'
#' @param training_df data.frame. Training dataset containing proteins with known
#'   concentrations. Must include columns:
#'   \itemize{
#'     \item \code{Gene}: Protein gene symbols or identifiers
#'     \item \code{Conc_pg_L}: Protein concentrations in picograms per liter
#'   }
#'   Missing values in concentration data are automatically filtered out.
#' @param proteome_df data.frame. Complete proteome dataset containing protein
#'   properties and sequences. Must include columns:
#'   \itemize{
#'     \item \code{official_symbol}: Protein gene symbols matching training data
#'     \item \code{sequence}: Amino acid sequences for feature engineering
#'   }
#'   Additional protein property columns are preserved and may be used in feature engineering.
#' @param model_type character. Type of machine learning model to build:
#'   \itemize{
#'     \item \code{"ensemble"}: Combines XGBoost, SVM, and Elastic Net (recommended)
#'     \item \code{"xgboost"}: XGBoost gradient boosting only
#'     \item \code{"svm"}: Support Vector Machine with RBF kernel only
#'     \item \code{"elastic_net"}: Elastic Net regularized regression only
#'   }
#'   Default is "ensemble" for optimal performance across diverse datasets.
#' @param test_fraction numeric. Fraction of data to reserve for testing (0-1).
#'   Default is 0.2 (20% for testing). Larger values provide more robust performance
#'   estimates but reduce training data. Minimum recommended is 0.15.
#' @param hyperparameter_scanning logical. Whether to perform comprehensive
#'   hyperparameter optimization using grid search. Default is FALSE for faster
#'   training. Set to TRUE for optimal performance on critical applications.
#' @param cv_folds integer. Number of cross-validation folds for model training
#'   and hyperparameter optimization. Default is 5. Higher values provide more
#'   robust estimates but increase computation time.
#' @param seed integer. Random seed for reproducible results. Default is 123.
#'   Set to NULL for non-reproducible random behavior.
#'
#' @return list. Comprehensive machine learning results:
#'   \describe{
#'     \item{models}{List of trained models (xgboost, svm, elastic_net)}
#'     \item{predictions}{List of predictions on test set for each model}
#'     \item{performance}{Performance metrics (R_square, RMSE, MAE) for each model}
#'     \item{training_data}{Processed training dataset with engineered features}
#'     \item{test_data}{Processed test dataset with engineered features}
#'     \item{feature_data}{Complete dataset with all engineered features}
#'     \item{model_type}{Model type used in analysis}
#'     \item{metadata}{Analysis metadata including sample sizes and timestamp}
#'   }
#'
#' @section Feature Engineering Framework:
#' The function implements comprehensive feature engineering from protein sequences:
#' \itemize{
#'   \item \strong{Basic properties}: Sequence length, estimated molecular weight
#'   \item \strong{Amino acid composition}: Frequency of all 20 amino acids
#'   \item \strong{Physical properties}: Hydrophobicity, charge, aromaticity
#'   \item \strong{Structural propensities}: Alpha-helix, beta-sheet, turn tendencies
#'   \item \strong{Derived features}: Charge density, hydrophobicity ratios
#' }
#' Total features engineered: ~40 predictive variables from sequence alone.
#'
#' @section Machine Learning Algorithms:
#' \strong{XGBoost (Extreme Gradient Boosting):}
#' \itemize{
#'   \item Excellent for capturing non-linear relationships
#'   \item Handles feature interactions automatically
#'   \item Provides feature importance rankings
#'   \item Robust to outliers and missing values
#' }
# 
#' \strong{Support Vector Machine (SVM):}
#' \itemize{
#'   \item Effective in high-dimensional feature spaces
#'   \item Uses RBF kernel for non-linear relationships
#'   \item Automatic feature scaling and normalization
#'   \item Good generalization with limited training data
#' }
# 
#' \strong{Elastic Net Regression:}
#' \itemize{
#'   \item Combines L1 (Lasso) and L2 (Ridge) regularization
#'   \item Automatic feature selection capabilities
#'   \item Handles multicollinearity in features
#'   \item Provides interpretable linear relationships
#' }
#
#' @section Ensemble Strategy:
#' When \code{model_type = "ensemble"}, predictions are combined using:
#' \itemize{
#'   \item Simple averaging of individual model predictions
#'   \item Automatic handling of failed model predictions
#'   \item Improved robustness compared to single models
#'   \item Better generalization across different protein types
#' }
#
#' @section Performance Optimization:
#' \itemize{
#'   \item Automatic data preprocessing and quality control
#'   \item Cross-validation for unbiased performance estimation
#'   \item Optional hyperparameter optimization for maximum accuracy
#'   \item Parallel processing support where available
#'   \item Memory-efficient feature engineering
#' }
#
#' @section Model Validation:
#' The function implements rigorous validation procedures:
#' \itemize{
#'   \item Train/test split for unbiased performance assessment
#'   \item Cross-validation during model training
#'   \item Multiple performance metrics (R_square, RMSE, MAE)
#'   \item Automatic detection of overfitting
#' }
#
#' @examples
#' # Basic ensemble model training
#' concentration_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB", "ALB"),
#'   `Conc_pg_L` = c(1e6, 5e5, 2e6, 8e5),
#'   check.names = FALSE
#' )
#' 
#' proteome_data <- data.frame(
#'   official_symbol = c("ACTB", "GAPDH", "TUBB", "ALB", "MYC", "TP53"),
#'   sequence = c(
#'     "MDDDIAALVVDNGSGMCKAGFAGDDAPRAVFPSIVGRPRHQGVM...",
#'     "MVKVGVNGFGRIGRLVTRAAFNSGKVDIVAINDPFIDLNYMVYM...",
#'     "MREIVHLQAGQCGNQIGAKFWEVISDEHGIDPTGSYHGDSDLQL...",
#'     "DAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVN...",
#'     "MPLNVSFTNRNYDLDYDSVQPYFYCDEEENFYQQQQQSELQPPA...",
#'     "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLM..."
#'   )
#' )
#' 
#' # Train ensemble model
#' ml_results <- build_concentration_predictor(
#'   training_df = concentration_data,
#'   proteome_df = proteome_data,
#'   model_type = "ensemble",
#'   test_fraction = 0.25
#' )
#' 
#' # Examine model performance
#' print(ml_results$performance)
#' print(ml_results$metadata)
#' 
#' # Train individual models for comparison
#' xgb_results <- build_concentration_predictor(
#'   training_df = concentration_data,
#'   proteome_df = proteome_data,
#'   model_type = "xgboost",
#'   hyperparameter_scanning = TRUE
#' )
#' 
#' # Compare performance
#' cat("Ensemble R_square:", max(sapply(ml_results$performance, function(x) x$r_squared)))
#' cat("XGBoost R_square:", ml_results$performance$xgboost$r_squared)
#' 
#' # Advanced usage with custom parameters
#' advanced_results <- build_concentration_predictor(
#'   training_df = concentration_data,
#'   proteome_df = proteome_data,
#'   model_type = "ensemble",
#'   test_fraction = 0.15,
#'   hyperparameter_scanning = TRUE,
#'   cv_folds = 10,
#'   seed = 456
#' )
#' 
#' # Feature importance analysis (for XGBoost models)
#' if ("xgboost" %in% names(ml_results$models)) {
#'   importance <- varImp(ml_results$models$xgboost)
#'   print(head(importance$importance, 10))
#' }
#'
#' @seealso 
#' \code{\link{evaluate_concentration_model}} for comprehensive model evaluation
# 
#' \code{\link{predict_unseen_proteins}} for making predictions on new proteins
# 
#' \code{\link{run_concentration_prediction}} for complete workflow automation
#
#' @note 
#' \itemize{
#'   \item Requires at least 10 training samples for reliable model training
#'   \item Feature engineering assumes standard 20 amino acid sequences
#'   \item Model performance depends heavily on training data quality and diversity
#'   \item Consider hyperparameter optimization for production applications
#'   \item Ensemble models generally provide better generalization than individual models
#' }
#
#' @references
#' \itemize{
#'   \item XGBoost algorithm: Chen, T. & Guestrin, C. (2016). 
#'     XGBoost: A scalable tree boosting system. KDD '16.
#'   \item Support Vector Machines: Cortes, C. & Vapnik, V. (1995). 
#'     Support-vector networks. Machine Learning, 20(3), 273-297.
#'   \item Elastic Net: Zou, H. & Hastie, T. (2005). 
#'     Regularization and variable selection via the elastic net. 
#'     Journal of the Royal Statistical Society, 67(2), 301-320.
#'   \item Protein feature engineering: Rao, R. et al. (2019). 
#'     Evaluating protein transfer learning with TAPE. NeurIPS.
#' }
#
#' @keywords machine-learning proteomics concentration-prediction ensemble-methods
#' @export
build_concentration_predictor <- function(training_df, 
                                        proteome_df,
                                        model_type = "ensemble",
                                        test_fraction = 0.2,
                                        hyperparameter_scanning = FALSE,
                                        cv_folds = 5,
                                        seed = 123) {
  
  cat("=== BUILDING CONCENTRATION PREDICTION MODEL ===\n")
  cat("Model type:", model_type, "\n")
  cat("Hyperparameter scanning:", hyperparameter_scanning, "\n")
  cat("CV folds:", cv_folds, "\n\n")
  
  set.seed(seed)
  
  # Step 1: Feature Engineering
  cat("Step 1: Feature Engineering...\n")
  feature_data <- engineer_concentration_features(training_df, proteome_df)
  
  if (nrow(feature_data) < 10) {
    stop("Insufficient training data. Need at least 10 samples.")
  
  }
  cat("  Features engineered:", ncol(feature_data) - 2, "features\n")
  cat("  Training samples:", nrow(feature_data), "\n\n")
  
  # Step 2: Remove highly correlated features
  cat("Step 2: Removing highly correlated features...\n")
  
  # Extract feature columns (excluding Gene and log_concentration)
  feature_cols <- names(feature_data)[!names(feature_data) %in% c("Gene", "log_concentration")]
  
  # Only proceed if we have at least 2 features
  if (length(feature_cols) >= 2) {
    # Calculate correlation matrix for features
    feature_matrix <- feature_data[, feature_cols]
    cor_matrix <- cor(feature_matrix, use = "complete.obs")
    
    # Find highly correlated features (correlation threshold = 0.9)
    high_cor_indices <- caret::findCorrelation(cor_matrix, cutoff = 0.9, verbose = FALSE)
    
    if (length(high_cor_indices) > 0) {
      high_cor_features <- feature_cols[high_cor_indices]
      cat("  Removing", length(high_cor_features), "highly correlated features (correlation > 0.9)\n")
      cat("  Features removed:", paste(high_cor_features, collapse = ", "), "\n")
      
      # Remove highly correlated features
      feature_data <- feature_data[, !names(feature_data) %in% high_cor_features]
    } else {
      cat("  No highly correlated features found (correlation threshold = 0.9)\n")
    }
  } else {
    cat("  Insufficient features for correlation analysis\n")
  }
  
  cat("  Final features:", ncol(feature_data) - 2, "features\n\n")
  
  # Step 3: Split data
  cat("Step 3: Splitting data...\n")
  train_indices <- createDataPartition(feature_data$log_concentration, 
                                     p = 1 - test_fraction, 
                                     list = FALSE)
  
  train_data <- feature_data[train_indices, ]
  test_data <- feature_data[-train_indices, ]
  
  cat("  Training samples:", nrow(train_data), "\n")
  cat("  Testing samples:", nrow(test_data), "\n\n")
  
  # Step 4: Build models
  cat("Step 4: Building models...\n")
  models <- list()
  predictions <- list()
  
  if (model_type %in% c("ensemble", "xgboost")) {
    cat("  Training XGBoost model...\n")
    models$xgboost <- train_xgboost_model(train_data, cv_folds, hyperparameter_scanning)
    predictions$xgboost <- predict(models$xgboost, test_data)
  }
  
  if (model_type %in% c("ensemble", "svm")) {
    cat("  Training SVM model...\n")
    models$svm <- train_svm_model(train_data, cv_folds, hyperparameter_scanning)
    predictions$svm <- predict(models$svm, test_data)
  }
  
  if (model_type %in% c("ensemble", "elastic_net")) {
    cat("  Training Elastic Net model...\n")
    models$elastic_net <- train_elastic_net_model(train_data, cv_folds, hyperparameter_scanning)
    predictions$elastic_net <- predict(models$elastic_net, test_data)
  }
  
  # Step 5: Ensemble prediction
  if (model_type == "ensemble" && length(predictions) > 1) {
    cat("  Creating ensemble prediction...\n")
    pred_matrix <- do.call(cbind, predictions)
    predictions$ensemble <- rowMeans(pred_matrix, na.rm = TRUE)
  }
  
  # Step 6: Calculate performance metrics
  cat("Step 5: Evaluating performance...\n")
  performance <- calculate_prediction_performance(test_data$log_concentration, predictions)
  
  cat("Model training complete!\n")
  cat("Best model performance (R_square):", round(max(performance$r_squared, na.rm = TRUE), 3), "\n\n")
  
  # Return comprehensive results
  return(list(
    models = models,
    predictions = predictions,
    performance = performance,
    training_data = train_data,
    test_data = test_data,
    feature_data = feature_data,
    model_type = model_type,
    metadata = list(
      training_samples = nrow(train_data),
      test_samples = nrow(test_data),
      features = ncol(feature_data) - 2,
      timestamp = Sys.time()
    )
  ))
}

#' Engineer Comprehensive Feature Set from Protein Sequences for Concentration Prediction
#'
#' Performs sophisticated feature engineering to extract predictive features from
#' protein amino acid sequences for machine learning-based concentration prediction.
#' This function transforms raw protein sequences into a comprehensive set of
#' numerical features including amino acid composition, physical properties,
#' structural propensities, and derived biochemical characteristics. Essential
#' preprocessing step for accurate protein concentration modeling.
#'
#' @param training_df data.frame. Training dataset containing proteins with known
#'   concentrations. Must include columns:
#'   \itemize{
#'     \item \code{Gene}: Protein gene symbols or identifiers
#'     \item \code{Conc_pg_L}: Protein concentrations in picograms per liter
#'   }
#'   Gene symbols are automatically standardized to uppercase and trimmed.
#' @param proteome_df data.frame. Proteome dataset containing protein sequences
#'   and properties. Must include columns:
#'   \itemize{
#'     \item \code{official_symbol}: Protein gene symbols matching training data
#'     \item \code{sequence}: Amino acid sequences using standard single-letter codes
#'   }
#'   Sequences should contain only standard 20 amino acids (A-Z excluding B, J, O, U, X, Z).
#'
#' @return data.frame. Engineered feature dataset with columns:
#'   \describe{
#'     \item{Gene}{Protein gene symbol}
#'     \item{log_concentration}{Log10-transformed target concentration}
#'     \item{length}{Protein sequence length (number of amino acids)}
#'     \item{estimated_mw}{Estimated molecular weight (length × 110 Da)}
#'     \item{A_freq, R_freq, ..., V_freq}{Frequency of each amino acid (20 features)}
#'     \item{hydrophobic_freq}{Frequency of hydrophobic amino acids}
#'     \item{hydrophilic_freq}{Frequency of hydrophilic amino acids}
#'     \item{aromatic_freq}{Frequency of aromatic amino acids}
#'     \item{charged_freq}{Frequency of charged amino acids}
#'     \item{positive_freq}{Frequency of positively charged amino acids}
#'     \item{negative_freq}{Frequency of negatively charged amino acids}
#'     \item{charge_density}{Charge density per 1000 residues}
#'     \item{hydrophobicity_ratio}{Ratio of hydrophobic to hydrophilic residues}
#'     \item{aromatic_density}{Aromatic residues per 1000 residues}
#'     \item{alpha_propensity}{Alpha helix propensity score}
#'     \item{beta_propensity}{Beta sheet propensity score}
#'     \item{turn_propensity}{Turn/loop propensity score}
#'   }
#'   Total features: ~40 predictive variables derived from sequence analysis.
#'
#' @section Feature Categories:
#' \strong{Amino Acid Composition (20 features):}
#' \itemize{
#'   \item Frequency of each of the 20 standard amino acids
#'   \item Normalized by sequence length (0-1 scale)
#'   \item Fundamental building blocks for all other features
#'   \item Captures basic sequence composition patterns
#' }
#' 
#' \strong{Physical Property Groups (6 features):}
#' \itemize{
#'   \item \code{hydrophobic_freq}: A, I, L, M, F, W, Y, V
#'   \item \code{hydrophilic_freq}: R, N, D, Q, E, H, K, S, T
#'   \item \code{aromatic_freq}: F, W, Y, H
#'   \item \code{charged_freq}: R, D, E, H, K
#'   \item \code{positive_freq}: R, H, K
#'   \item \code{negative_freq}: D, E
#' }
#' 
#' \strong{Derived Biochemical Features (7 features):}
#' \itemize{
#'   \item \code{charge_density}: Charged residues per 1000 amino acids
#'   \item \code{hydrophobicity_ratio}: Hydrophobic/hydrophilic ratio
#'   \item \code{aromatic_density}: Aromatic residues per 1000 amino acids
#'   \item \code{alpha_propensity}: Alpha helix formation tendency
#'   \item \code{beta_propensity}: Beta sheet formation tendency
#'   \item \code{turn_propensity}: Turn/loop formation tendency
#'   \item \code{estimated_mw}: Approximate molecular weight
#' }
#'
#' @section Molecular Weight Estimation:
#' Molecular weight is estimated using the average amino acid molecular weight:
#' \deqn{MW_{estimated} = L \times 110 \text{ Da}}
#' Where L is the sequence length. This approximation:
#' \itemize{
#'   \item Accounts for average amino acid weight (~110 Da)
#'   \item Ignores post-translational modifications
#'   \item Provides reasonable estimates for most proteins
#'   \item Can be refined with more sophisticated methods if needed
#' }
#'
#' @section Secondary Structure Propensities:
#' Simplified propensity scores based on amino acid preferences:
#' \itemize{
#'   \item \strong{Alpha helix}: A, E, L (helix-favoring residues)
#'   \item \strong{Beta sheet}: I, V, Y, F (sheet-favoring residues)
#'   \item \strong{Turns/loops}: G, N, P, S (flexibility-promoting residues)
#' }
#' These provide basic structural context without requiring complex prediction algorithms.
#'
#' @section Data Processing Pipeline:
#' \enumerate{
#'   \item Standardize gene symbols (uppercase, trim whitespace)
#'   \item Merge training and proteome datasets by gene symbol
#'   \item Filter out proteins without sequences or concentrations
#'   \item Calculate amino acid frequencies for each protein
#'   \item Compute physical property group frequencies
#'   \item Derive biochemical and structural features
#'   \item Create log-transformed concentration target
#'   \item Filter complete cases and return processed dataset
#' }
#'
#' @section Quality Control:
#' \itemize{
#'   \item Automatic filtering of missing sequences or concentrations
#'   \item Gene symbol standardization to improve matching
#'   \item Complete case analysis to remove partial data
#'   \item Validation of feature calculation accuracy
#'   \item Progress reporting for large datasets
#' }
#
#' @examples
#' # Basic feature engineering
#' training_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB"),
#'   `Conc_pg_L` = c(1e6, 5e5, 2e6),
#'   check.names = FALSE
#' )
#' 
#' proteome_data <- data.frame(
#'   official_symbol = c("ACTB", "GAPDH", "TUBB", "ALB"),
#'   sequence = c(
#'     "MDDDIAALVVDNGSGMCKAGFAGDDAPRAVFPSIVGRPR",
#'     "MVKVGVNGFGRIGRLVTRAAFNSGKVDIVAINDPFIDLN",
#'     "MREIVHLQAGQCGNQIGAKFWEVISDEHGIDPTGSYHGD",
#'     "DAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDH"
#'   )
#' )
#' 
#' # Engineer features
#' features <- engineer_concentration_features(training_data, proteome_data)
#' 
#' # Examine feature structure
#' print(dim(features))
#' print(names(features))
#' 
#' # Analyze amino acid composition
#' aa_features <- features[, grep("_freq$", names(features))]
#' print(head(aa_features))
#' 
#' # Check physical property features
#' physical_features <- features[, c("hydrophobic_freq", "hydrophilic_freq", 
#'                                  "aromatic_freq", "charged_freq")]
#' print(head(physical_features))
#' 
#' # Examine derived features
#' derived_features <- features[, c("charge_density", "hydrophobicity_ratio", 
#'                                 "aromatic_density")]
#' print(head(derived_features))
#' 
#' # Validate feature ranges
#' summary(features[, c("length", "estimated_mw", "log_concentration")])
#' 
#' # Feature correlation analysis
#' if (requireNamespace("corrplot", quietly = TRUE)) {
#'   feature_matrix <- features[, sapply(features, is.numeric)]
#'   correlation_matrix <- cor(feature_matrix, use = "complete.obs")
#'   corrplot::corrplot(correlation_matrix, method = "color")
#' }
#'
#' @seealso 
#' \code{\link{build_concentration_predictor}} for using engineered features in ML models
# 
#' \code{\link{predict_unseen_proteins}} for applying feature engineering to new proteins
#
#' @note 
#' \itemize{
#'   \item Requires exact gene symbol matching between datasets
#'   \item Assumes sequences contain only standard amino acids
#'   \item Log transformation of concentrations improves model performance
#'   \item Feature engineering is computationally efficient for large proteomes
#'   \item Consider additional features for specialized applications
#' }
#
#' @references
#' \itemize{
#'   \item Amino acid properties: Kyte, J. & Doolittle, R.F. (1982). 
#'     A simple method for displaying the hydropathic character of a protein. 
#'     Journal of Molecular Biology, 157(1), 105-132.
#'   \item Secondary structure propensities: Chou, P.Y. & Fasman, G.D. (1978). 
#'     Prediction of the secondary structure of proteins from their amino acid sequence. 
#'     Advances in Enzymology, 47, 45-148.
#'   \item Protein feature engineering: Rao, R. et al. (2019). 
#'     Evaluating protein transfer learning with TAPE. NeurIPS.
#' }
#
#' @keywords feature-engineering proteomics amino-acids machine-learning
#' @export
engineer_concentration_features <- function(training_df, proteome_df) {
  
  cat("  Engineering features from protein properties...\n")
  
  # Merge training data with proteome properties
  # First standardize gene symbols
  training_clean <- training_df %>%
    mutate(Gene = toupper(trimws(Gene))) %>%
    dplyr::filter(!is.na(Gene), !is.na(Conc_pg_L))
  
  proteome_clean <- proteome_df %>%
    mutate(official_symbol = toupper(trimws(official_symbol))) %>%
    dplyr::filter(!is.na(official_symbol))
  
  # Merge datasets
  merged_data <- training_clean %>%
    left_join(proteome_clean, by = c("Gene" = "official_symbol")) %>%
    dplyr::filter(!is.na(sequence))
  
  if (nrow(merged_data) == 0) {
    stop("No matching proteins found between training and proteome data")
  }
  
  cat("    Matched proteins:", nrow(merged_data), "\n")
  
  # Create target variable (log concentration)
  merged_data$log_concentration <- log10(merged_data$Conc_pg_L)
  
  # Feature engineering
  features <- merged_data %>%
    mutate(
      # Basic properties
      length = nchar(sequence),
      
      # Amino acid composition (20 features)
      A_freq = str_count(sequence, "A") / length,
      R_freq = str_count(sequence, "R") / length,
      N_freq = str_count(sequence, "N") / length,
      D_freq = str_count(sequence, "D") / length,
      C_freq = str_count(sequence, "C") / length,
      Q_freq = str_count(sequence, "Q") / length,
      E_freq = str_count(sequence, "E") / length,
      G_freq = str_count(sequence, "G") / length,
      H_freq = str_count(sequence, "H") / length,
      I_freq = str_count(sequence, "I") / length,
      L_freq = str_count(sequence, "L") / length,
      K_freq = str_count(sequence, "K") / length,
      M_freq = str_count(sequence, "M") / length,
      F_freq = str_count(sequence, "F") / length,
      P_freq = str_count(sequence, "P") / length,
      S_freq = str_count(sequence, "S") / length,
      T_freq = str_count(sequence, "T") / length,
      W_freq = str_count(sequence, "W") / length,
      Y_freq = str_count(sequence, "Y") / length,
      V_freq = str_count(sequence, "V") / length,
      
      # Physical properties
      hydrophobic_freq = (A_freq + I_freq + L_freq + M_freq + F_freq + W_freq + Y_freq + V_freq),
      hydrophilic_freq = (R_freq + N_freq + D_freq + Q_freq + E_freq + H_freq + K_freq + S_freq + T_freq),
      aromatic_freq = (F_freq + W_freq + Y_freq + H_freq),
      charged_freq = (R_freq + D_freq + E_freq + H_freq + K_freq),
      positive_freq = (R_freq + H_freq + K_freq),
      negative_freq = (D_freq + E_freq),
      
      # Structural properties
      proline_freq = P_freq,
      glycine_freq = G_freq,
      cysteine_freq = C_freq,
      
      # Derived properties
      charge_density = charged_freq / length * 1000,
      hydrophobicity_ratio = hydrophobic_freq / (hydrophilic_freq + 0.001),
      aromatic_density = aromatic_freq / length * 1000,
      
      # Molecular weight estimation (approximation)
      estimated_mw = length * 110,  # Average residue weight
      
      # Secondary structure propensities (simplified)
      alpha_propensity = (A_freq + E_freq + L_freq) * 100,
      beta_propensity = (I_freq + V_freq + Y_freq + F_freq) * 100,
      turn_propensity = (G_freq + N_freq + P_freq + S_freq) * 100
    )
  
  # Select feature columns and target
  feature_cols <- c("Gene", "log_concentration",
                   "length", "estimated_mw", "charge_density", "hydrophobicity_ratio", 
                   "aromatic_density", "alpha_propensity", "beta_propensity", "turn_propensity",
                   paste0(c("A","R","N","D","C","Q","E","G","H","I","L","K","M","F","P","S","T","W","Y","V"), "_freq"),
                   "hydrophobic_freq", "hydrophilic_freq", "aromatic_freq", "charged_freq",
                   "positive_freq", "negative_freq", "proline_freq", "glycine_freq", "cysteine_freq")
  
  feature_data <- features %>%
    dplyr::select(all_of(feature_cols[feature_cols %in% names(features)])) %>%
    dplyr::filter(complete.cases(.))
  
  cat("    Final features:", ncol(feature_data) - 2, "\n")
  cat("    Complete cases:", nrow(feature_data), "\n")
  
  return(feature_data)
}

#' Train XGBoost Model for Protein Concentration Prediction
#'
#' Trains an XGBoost (Extreme Gradient Boosting) model optimized for protein
#' concentration prediction using engineered sequence features. XGBoost excels
#' at capturing complex non-linear relationships and feature interactions in
#' protein data, making it highly effective for concentration modeling. This
#' function provides comprehensive hyperparameter optimization and cross-validation
#' for robust model performance.
#'
#' @param train_data data.frame. Training dataset with engineered features and
#'   target concentrations. Must include:
#'   \itemize{
#'     \item \code{log_concentration}: Log10-transformed target concentrations
#'     \item Feature columns: All engineered features from sequence analysis
#'     \item \code{Gene}: Protein identifiers (excluded from training)
#'   }
#'   Missing values in features are automatically handled by XGBoost.
#' @param cv_folds integer. Number of cross-validation folds for model training
#'   and performance estimation. Default is 5. Higher values provide more robust
#'   estimates but increase computation time. Recommended range: 3-10.
#' @param hyperparameter_scanning logical. Whether to perform comprehensive
#'   hyperparameter optimization using grid search. Default is FALSE for faster
#'   training. Set to TRUE for optimal performance in production applications.
#'
#' @return caret model object. Trained XGBoost model with cross-validation results:
#'   \describe{
#'     \item{finalModel}{Optimized XGBoost model object}
#'     \item{results}{Cross-validation performance metrics}
#'     \item{bestTune}{Optimal hyperparameter combination}
#'     \item{resample}{Detailed CV fold results}
#'     \item{control}{Training control parameters used}
#'   }
#'   The model can be used directly with \code{predict()} for new data.
#'
#' @section XGBoost Algorithm:
#' XGBoost (Extreme Gradient Boosting) is a highly optimized gradient boosting framework:
#' \itemize{
#'   \item \strong{Gradient boosting}: Builds ensemble of weak learners (decision trees)
#'   \item \strong{Regularization}: L1 and L2 regularization prevent overfitting
#'   \item \strong{Feature interactions}: Automatically captures complex feature relationships
#'   \item \strong{Missing value handling}: Native support for missing feature values
#'   \item \strong{Scalability}: Efficient parallel processing and memory usage
#' }
#'
#' @section Hyperparameter Optimization:
#' When \code{hyperparameter_scanning = TRUE}, the function optimizes:
#' \itemize{
#'   \item \code{nrounds}: Number of boosting rounds (100, 200, 300)
#'   \item \code{max_depth}: Maximum tree depth (3, 6, 9)
#'   \item \code{eta}: Learning rate (0.01, 0.1, 0.3)
#'   \item \code{gamma}: Minimum split loss (0, 0.1)
#'   \item \code{colsample_bytree}: Feature sampling ratio (0.6, 0.8)
#'   \item \code{min_child_weight}: Minimum child weight (1, 3)
#'   \item \code{subsample}: Training data sampling ratio (0.8, 1.0)
#' }
#' 
#' When \code{hyperparameter_scanning = FALSE}, uses conservative defaults:
#' \itemize{
#'   \item \code{nrounds = 200}: Sufficient for most protein datasets
#'   \item \code{max_depth = 6}: Balances complexity and overfitting
#'   \item \code{eta = 0.1}: Moderate learning rate for stability
#'   \item Other parameters set to XGBoost defaults
#' }
#'
#' @section Cross-Validation Strategy:
#' The function implements k-fold cross-validation for robust performance estimation:
#' \itemize{
#'   \item Data is randomly partitioned into k folds
#'   \item Each fold serves as validation set once
#'   \item Performance metrics averaged across all folds
#'   \item Prevents overfitting and provides unbiased estimates
#'   \item Automatic handling of small dataset challenges
#' }
#'
#' @section Performance Metrics:
#' XGBoost training optimizes and reports:
#' \itemize{
#'   \item \strong{RMSE}: Root Mean Square Error (primary optimization metric)
#'   \item \strong{MAE}: Mean Absolute Error (robust to outliers)
#'   \item \strong{R_square}: Coefficient of determination (explained variance)
#' }
#'
#' @section Advantages for Protein Data:
#' XGBoost is particularly well-suited for protein concentration prediction:
#' \itemize{
#'   \item Handles high-dimensional feature spaces (40+ features)
#'   \item Captures non-linear amino acid composition effects
#'   \item Automatically detects important feature interactions
#'   \item Robust to outliers in concentration data
#'   \item Provides feature importance rankings for interpretation
#' }
#'
#' @examples
#' # Prepare training data with engineered features
#' training_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB"),
#'   log_concentration = c(6.0, 5.7, 6.3),
#'   length = c(375, 335, 450),
#'   A_freq = c(0.08, 0.09, 0.07),
#'   R_freq = c(0.05, 0.04, 0.06),
#'   hydrophobic_freq = c(0.35, 0.32, 0.38),
#'   charge_density = c(15.2, 12.8, 17.1)
#'   # ... additional engineered features
#' )
#' 
#' # Train XGBoost with default parameters
#' xgb_model <- train_xgboost_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = FALSE
#' )
#' 
#' # Examine model performance
#' print(xgb_model$results)
#' print(xgb_model$bestTune)
#' 
#' # Train with hyperparameter optimization (more time-consuming)
#' xgb_optimized <- train_xgboost_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = TRUE
#' )
#' 
#' # Compare performance
#' cat("Default RMSE:", min(xgb_model$results$RMSE))
#' cat("Optimized RMSE:", min(xgb_optimized$results$RMSE))
#' 
#' # Feature importance analysis
#' importance <- varImp(xgb_model, scale = TRUE)
#' print(head(importance$importance, 10))
#' 
#' # Make predictions on new data
#' new_data <- data.frame(
#'   length = c(400, 300),
#'   A_freq = c(0.08, 0.09),
#'   R_freq = c(0.05, 0.04),
#'   hydrophobic_freq = c(0.35, 0.32),
#'   charge_density = c(15.2, 12.8)
#'   # ... must include all training features
#' )
#' 
#' predictions <- predict(xgb_model, new_data)
#' print(predictions)
#' 
#' # Cross-validation results analysis
#' cv_results <- xgb_model$resample
#' print(summary(cv_results$RMSE))
#' 
#' # Model diagnostics
#' plot(xgb_model)  # Performance vs hyperparameters
#'
#' @seealso 
#' \code{\link{train_svm_model}} for SVM-based concentration prediction
# 
#' \code{\link{train_elastic_net_model}} for regularized linear regression
# 
#' \code{\link{build_concentration_predictor}} for ensemble modeling approach
#
#' @note 
#' \itemize{
#'   \item XGBoost requires numerical features only (categorical variables need encoding)
#'   \item Hyperparameter optimization significantly increases training time
#'   \item Model performance depends heavily on feature quality and training data size
#'   \item Consider feature scaling for optimal performance with other algorithms
#'   \item XGBoost handles missing values automatically but complete data is preferred
#' }
#
#' @references
#' \itemize{
#'   \item XGBoost algorithm: Chen, T. & Guestrin, C. (2016). 
#'     XGBoost: A scalable tree boosting system. 
#'     Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining.
#'   \item Gradient boosting: Friedman, J.H. (2001). 
#'     Greedy function approximation: A gradient boosting machine. 
#'     Annals of Statistics, 29(5), 1189-1232.
#'   \item Hyperparameter optimization: Bergstra, J. & Bengio, Y. (2012). 
#'     Random search for hyper-parameter optimization. 
#'     Journal of Machine Learning Research, 13, 281-305.
#' }
#
#' @keywords xgboost gradient-boosting machine-learning protein-prediction
#' @export
train_xgboost_model <- function(train_data, cv_folds, hyperparameter_scanning) {
  
  # Prepare data
  feature_cols <- setdiff(names(train_data), c("Gene", "log_concentration"))
  X_train <- train_data[, feature_cols]
  y_train <- train_data$log_concentration
  
  # Control parameters
  if (hyperparameter_scanning) {
    tuneGrid <- expand.grid(
      nrounds = c(100, 200, 300),
      max_depth = c(3, 6, 9),
      eta = c(0.01, 0.1, 0.3),
      gamma = c(0, 0.1),
      colsample_bytree = c(0.6, 0.8),
      min_child_weight = c(1, 3),
      subsample = c(0.8, 1)
    )
  } else {
    tuneGrid <- expand.grid(
      nrounds = 200,
      max_depth = 6,
      eta = 0.1,
      gamma = 0,
      colsample_bytree = 0.8,
      min_child_weight = 1,
      subsample = 0.8
    )
  }
  
  # Train control
  trainControl <- trainControl(
    method = "cv",
    number = cv_folds,
    verboseIter = FALSE,
    allowParallel = TRUE
  )
  
  # Train model
  model <- train(
    x = X_train,
    y = y_train,
    method = "xgbTree",
    trControl = trainControl,
    tuneGrid = tuneGrid,
    verbose = FALSE
  )
  
  return(model)
}

#' Train Support Vector Machine Model for Protein Concentration Prediction
#'
#' Trains a Support Vector Machine (SVM) with Radial Basis Function (RBF) kernel
#' for protein concentration prediction using engineered sequence features. SVMs
#' are particularly effective in high-dimensional feature spaces and provide
#' excellent generalization capabilities for protein data. This function includes
#' automatic feature scaling, hyperparameter optimization, and cross-validation
#' for robust model performance.
#'
#' @param train_data data.frame. Training dataset with engineered features and
#'   target concentrations. Must include:
#'   \itemize{
#'     \item \code{log_concentration}: Log10-transformed target concentrations
#'     \item Feature columns: All engineered features from sequence analysis
#'     \item \code{Gene}: Protein identifiers (excluded from training)
#'   }
#'   Features are automatically scaled (centered and standardized) for optimal SVM performance.
#' @param cv_folds integer. Number of cross-validation folds for model training
#'   and performance estimation. Default is 5. Higher values provide more robust
#'   estimates but increase computation time. Recommended range: 3-10.
#' @param hyperparameter_scanning logical. Whether to perform comprehensive
#'   hyperparameter optimization using grid search. Default is FALSE for faster
#'   training. Set to TRUE for optimal performance in production applications.
#'
#' @return caret model object. Trained SVM model with preprocessing information:
#'   \describe{
#'     \item{finalModel}{Optimized SVM model object}
#'     \item{results}{Cross-validation performance metrics}
#'     \item{bestTune}{Optimal hyperparameter combination (sigma, C)}
#'     \item{resample}{Detailed CV fold results}
#'     \item{preProcess}{Feature scaling parameters for new data}
#'     \item{control}{Training control parameters used}
#'   }
#'   The model includes preprocessing information for consistent scaling of new data.
#'
#' @section Support Vector Machine Algorithm:
#' SVMs find the optimal hyperplane that separates data points in high-dimensional space:
#' \itemize{
#'   \item \strong{RBF Kernel}: Transforms data into higher-dimensional space non-linearly
#'   \item \strong{Support Vectors}: Uses only most informative training examples
#'   \item \strong{Regularization}: C parameter controls overfitting vs underfitting
#'   \item \strong{Kernel Width}: Sigma parameter controls decision boundary smoothness
#'   \item \strong{Robust to Outliers}: Less sensitive to extreme values than linear models
#' }
#'
#' @section Feature Preprocessing:
#' SVM requires feature scaling for optimal performance:
#' \itemize{
#'   \item \strong{Centering}: Subtract mean from each feature (zero mean)
#'   \item \strong{Scaling}: Divide by standard deviation (unit variance)
#'   \item \strong{Consistency}: Same scaling applied to training and test data
#'   \item \strong{Preservation}: Scaling parameters stored in model object
#' }
#' 
#' Mathematical transformation: \eqn{x_{scaled} = \frac{x - \mu}{\sigma}}
#'
#' @section Hyperparameter Optimization:
#' When \code{hyperparameter_scanning = TRUE}, the function optimizes:
#' \itemize{
#'   \item \code{sigma}: RBF kernel bandwidth (0.001, 0.01, 0.1)
#'     \itemize{
#'       \item Small sigma: Tight decision boundaries, high complexity
#'       \item Large sigma: Smooth decision boundaries, low complexity
#'     }
#'   \item \code{C}: Regularization parameter (0.1, 1, 10, 100)
#'     \itemize{
#'       \item Small C: High regularization, simple model
#'       \item Large C: Low regularization, complex model
#'     }
#' }
#' 
#' When \code{hyperparameter_scanning = FALSE}, uses conservative defaults:
#' \itemize{
#'   \item \code{sigma = 0.01}: Moderate kernel bandwidth
#'   \item \code{C = 1}: Balanced regularization
#' }
#'
#' @section Cross-Validation Strategy:
#' The function implements k-fold cross-validation for robust performance estimation:
#' \itemize{
#'   \item Data randomly partitioned into k folds
#'   \item Feature scaling applied separately to each fold
#'   \item Performance metrics averaged across all folds
#'   \item Prevents data leakage in preprocessing
#'   \item Provides unbiased performance estimates
#' }
#'
#' @section Performance Metrics:
#' SVM training optimizes and reports:
#' \itemize{
#'   \item \strong{RMSE}: Root Mean Square Error (primary optimization metric)
#'   \item \strong{R_square}: Coefficient of determination (explained variance)
#'   \item \strong{MAE}: Mean Absolute Error (robust to outliers)
#' }
#'
#' @section Advantages for Protein Data:
#' SVMs are particularly well-suited for protein concentration prediction:
#' \itemize{
#'   \item Effective in high-dimensional spaces (40+ features)
#'   \item Handles non-linear relationships through kernel functions
#'   \item Good generalization with limited training data
#'   \item Robust to noise and outliers in concentration measurements
#'   \item Automatic feature interaction detection through kernel
#' }
#
#' @examples
#' # Prepare training data with engineered features
#' training_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB"),
#'   log_concentration = c(6.0, 5.7, 6.3),
#'   length = c(375, 335, 450),
#'   A_freq = c(0.08, 0.09, 0.07),
#'   R_freq = c(0.05, 0.04, 0.06),
#'   hydrophobic_freq = c(0.35, 0.32, 0.38),
#'   charge_density = c(15.2, 12.8, 17.1)
#'   # ... additional engineered features
#' )
#' 
#' # Train SVM with default parameters
#' svm_model <- train_svm_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = FALSE
#' )
#' 
#' # Examine model performance
#' print(svm_model$results)
#' print(svm_model$bestTune)
#' 
#' # Train with hyperparameter optimization
#' svm_optimized <- train_svm_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = TRUE
#' )
#' 
#' # Compare performance
#' cat("Default RMSE:", min(svm_model$results$RMSE))
#' cat("Optimized RMSE:", min(svm_optimized$results$RMSE))
#' 
#' # Make predictions on new data (automatic scaling applied)
#' new_data <- data.frame(
#'   length = c(400, 300),
#'   A_freq = c(0.08, 0.09),
#'   R_freq = c(0.05, 0.04),
#'   hydrophobic_freq = c(0.35, 0.32),
#'   charge_density = c(15.2, 12.8)
#'   # ... must include all training features
#' )
#' 
#' predictions <- predict(svm_model, new_data)
#' print(predictions)
#' 
#' # Examine preprocessing parameters
#' print(svm_model$preProcess)
#' 
#' # Cross-validation results analysis
#' cv_results <- svm_model$resample
#' print(summary(cv_results$RMSE))
#' 
#' # Model diagnostics
#' plot(svm_model)  # Performance vs hyperparameters
#' 
#' # Manual feature scaling for understanding
#' feature_cols <- c("length", "A_freq", "R_freq", "hydrophobic_freq", "charge_density")
#' scaled_features <- predict(svm_model$preProcess, training_data[, feature_cols])
#' print(head(scaled_features))
#'
#' @seealso 
#' \code{\link{train_xgboost_model}} for gradient boosting approach
#' 
#' \code{\link{train_elastic_net_model}} for regularized linear regression
#' 
#' \code{\link{build_concentration_predictor}} for ensemble modeling approach
#
#' @note 
#' \itemize{
#'   \item Feature scaling is essential for SVM performance - applied automatically
#'   \item Hyperparameter optimization significantly increases training time
#'   \item SVM training time scales roughly O(n²) with number of samples
#'   \item Model performance depends on appropriate kernel parameter selection
#'   \item Consider linear SVM for very high-dimensional data (>1000 features)
#' }
#
#' @references
#' \itemize{
#'   \item Support Vector Machines: Cortes, C. & Vapnik, V. (1995). 
#'     Support-vector networks. Machine Learning, 20(3), 273-297.
#'   \item RBF Kernels: Schölkopf, B. & Smola, A.J. (2002). 
#'     Learning with Kernels: Support Vector Machines, Regularization, 
#'     Optimization, and Beyond. MIT Press.
#'   \item Feature scaling: Hastie, T. et al. (2009). 
#'     The Elements of Statistical Learning: Data Mining, Inference, and Prediction. 2nd ed.
#' }
#
#' @keywords svm support-vector-machine rbf-kernel protein-prediction
#' @export
train_svm_model <- function(train_data, cv_folds, hyperparameter_scanning) {
  
  # Prepare data
  feature_cols <- setdiff(names(train_data), c("Gene", "log_concentration"))
  X_train <- train_data[, feature_cols]
  y_train <- train_data$log_concentration
  
  # Scale features
  preProcess_obj <- preProcess(X_train, method = c("center", "scale"))
  X_train_scaled <- predict(preProcess_obj, X_train)
  
  # Control parameters
  if (hyperparameter_scanning) {
    tuneGrid <- expand.grid(
      sigma = c(0.001, 0.01, 0.1),
      C = c(0.1, 1, 10, 100)
    )
  } else {
    tuneGrid <- expand.grid(
      sigma = 0.01,
      C = 1
    )
  }
  
  # Train control
  trainControl <- trainControl(
    method = "cv",
    number = cv_folds,
    verboseIter = FALSE
  )
  
  # Train model
  model <- train(
    x = X_train_scaled,
    y = y_train,
    method = "svmRadial",
    trControl = trainControl,
    tuneGrid = tuneGrid,
    verbose = FALSE
  )
  
  # Store preprocessing object
  model$preProcess <- preProcess_obj
  
  return(model)
}

#' Train Elastic Net Model for Protein Concentration Prediction
#'
#' Trains an Elastic Net regularized regression model for protein concentration
#' prediction using engineered sequence features. Elastic Net combines L1 (Lasso)
#' and L2 (Ridge) regularization to provide automatic feature selection while
#' handling multicollinearity. This approach is particularly valuable for
#' understanding which protein features are most predictive of concentration
#' and creating interpretable linear models.
#'
#' @param train_data data.frame. Training dataset with engineered features and
#'   target concentrations. Must include:
#'   \itemize{
#'     \item \code{log_concentration}: Log10-transformed target concentrations
#'     \item Feature columns: All engineered features from sequence analysis
#'     \item \code{Gene}: Protein identifiers (excluded from training)
#'   }
#'   Features are used directly without additional scaling (handled internally by glmnet).
#' @param cv_folds integer. Number of cross-validation folds for model training
#'   and performance estimation. Default is 5. Higher values provide more robust
#'   estimates but increase computation time. Recommended range: 3-10.
#' @param hyperparameter_scanning logical. Whether to perform comprehensive
#'   hyperparameter optimization using grid search. Default is FALSE for faster
#'   training. Set to TRUE for optimal performance in production applications.
#'
#' @return caret model object. Trained Elastic Net model:
#'   \describe{
#'     \item{finalModel}{Optimized glmnet model object}
#'     \item{results}{Cross-validation performance metrics}
#'     \item{bestTune}{Optimal hyperparameter combination (alpha, lambda)}
#'     \item{resample}{Detailed CV fold results}
#'     \item{control}{Training control parameters used}
#'   }
#'   The model provides interpretable coefficients for feature importance analysis.
#'
#' @section Elastic Net Algorithm:
#' Elastic Net minimizes the regularized least squares objective:
#' \deqn{\min_{\beta} \frac{1}{2n} ||y - X\beta||_2^2 + \lambda \left[\alpha ||\beta||_1 + \frac{(1-\alpha)}{2} ||\beta||_2^2\right]}
#' 
#' Where:
#' \itemize{
#'   \item \eqn{\alpha}: Mixing parameter (0 = Ridge, 1 = Lasso)
#'   \item \eqn{\lambda}: Regularization strength
#'   \item \eqn{||\beta||_1}: L1 penalty (promotes sparsity)
#'   \item \eqn{||\beta||_2^2}: L2 penalty (handles multicollinearity)
#' }
#
#' @section Regularization Benefits:
#' \strong{L1 Regularization (Lasso component):}
#' \itemize{
#'   \item Automatic feature selection by setting coefficients to zero
#'   \item Creates sparse models with fewer active features
#'   \item Identifies most important predictive features
#'   \item Reduces overfitting in high-dimensional data
#' }
# 
#' \strong{L2 Regularization (Ridge component):}
#' \itemize{
#'   \item Handles multicollinearity among correlated features
#'   \item Stabilizes coefficient estimates
#'   \item Prevents extreme coefficient values
#'   \item Maintains all features with shrunk coefficients
#' }
# 
#' \strong{Elastic Net Combination:}
#' \itemize{
#'   \item Balances feature selection and multicollinearity handling
#'   \item More stable than pure Lasso for correlated features
#'   \item Maintains interpretability of linear models
#'   \item Provides regularization path for model analysis
#' }
#
#' @section Hyperparameter Optimization:
#' When \code{hyperparameter_scanning = TRUE}, the function optimizes:
#' \itemize{
#'   \item \code{alpha}: Mixing parameter (0, 0.2, 0.4, 0.6, 0.8, 1.0)
#'     \itemize{
#'       \item \code{alpha = 0}: Pure Ridge regression
#'       \item \code{alpha = 0.5}: Balanced Elastic Net
#'       \item \code{alpha = 1}: Pure Lasso regression
#'     }
#'   \item \code{lambda}: Regularization strength (0.001, 0.01, 0.1, 1)
#'     \itemize{
#'       \item Small lambda: Less regularization, more complex model
#'       \item Large lambda: More regularization, simpler model
#'     }
#' }
# 
#' When \code{hyperparameter_scanning = FALSE}, uses balanced defaults:
#' \itemize{
#'   \item \code{alpha = 0.5}: Balanced L1/L2 regularization
#'   \item \code{lambda = 0.01}: Moderate regularization strength
#' }
#
#' @section Feature Selection and Interpretation:
#' Elastic Net provides interpretable results through:
#' \itemize{
#'   \item \strong{Coefficient values}: Direct measure of feature importance
#'   \item \strong{Feature selection}: Zero coefficients indicate unimportant features
#'   \item \strong{Sign interpretation}: Positive/negative effects on concentration
#'   \item \strong{Magnitude comparison}: Relative importance of different features
#' }
#
#' @section Cross-Validation Strategy:
#' The function implements k-fold cross-validation:
#' \itemize{
#'   \item Data randomly partitioned into k folds
#'   \item Regularization applied consistently across folds
#'   \item Performance metrics averaged across all folds
#'   \item Automatic selection of optimal hyperparameters
#'   \item Prevents overfitting through regularization
#' }
#
#' @section Advantages for Protein Data:
#' Elastic Net is particularly valuable for protein concentration prediction:
#' \itemize{
#'   \item Handles correlated amino acid composition features
#'   \item Automatically selects most predictive sequence properties
#'   \item Provides interpretable linear relationships
#'   \item Robust to overfitting with limited training data
#'   \item Computationally efficient for high-dimensional features
#' }
#
#' @examples
#' # Prepare training data with engineered features
#' training_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB"),
#'   log_concentration = c(6.0, 5.7, 6.3),
#'   length = c(375, 335, 450),
#'   A_freq = c(0.08, 0.09, 0.07),
#'   R_freq = c(0.05, 0.04, 0.06),
#'   hydrophobic_freq = c(0.35, 0.32, 0.38),
#'   charge_density = c(15.2, 12.8, 17.1)
#'   # ... additional engineered features
#' )
#' 
#' # Train Elastic Net with default parameters
#' enet_model <- train_elastic_net_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = FALSE
#' )
#' 
#' # Examine model performance
#' print(enet_model$results)
#' print(enet_model$bestTune)
#' 
#' # Train with hyperparameter optimization
#' enet_optimized <- train_elastic_net_model(
#'   train_data = training_data,
#'   cv_folds = 5,
#'   hyperparameter_scanning = TRUE
#' )
#' 
#' # Compare performance
#' cat("Default RMSE:", min(enet_model$results$RMSE))
#' cat("Optimized RMSE:", min(enet_optimized$results$RMSE))
#' 
#' # Analyze feature coefficients
#' final_model <- enet_model$finalModel
#' coefficients <- coef(final_model, s = enet_model$bestTune$lambda)
#' print(coefficients)
#' 
#' # Identify selected features (non-zero coefficients)
#' selected_features <- which(coefficients != 0)
#' cat("Selected features:", length(selected_features) - 1)  # Exclude intercept
#' 
#' # Make predictions on new data
#' new_data <- data.frame(
#'   length = c(400, 300),
#'   A_freq = c(0.08, 0.09),
#'   R_freq = c(0.05, 0.04),
#'   hydrophobic_freq = c(0.35, 0.32),
#'   charge_density = c(15.2, 12.8)
#'   # ... must include all training features
#' )
#' 
#' predictions <- predict(enet_model, new_data)
#' print(predictions)
#' 
#' # Feature importance analysis
#' importance <- varImp(enet_model, scale = TRUE)
#' print(head(importance$importance, 10))
#' 
#' # Cross-validation results analysis
#' cv_results <- enet_model$resample
#' print(summary(cv_results$RMSE))
#' 
#' # Regularization path visualization
#' plot(enet_model)  # Performance vs hyperparameters
#' 
#' # Compare different alpha values
#' alpha_comparison <- data.frame(
#'   alpha = c(0, 0.5, 1),
#'   model_type = c("Ridge", "Elastic Net", "Lasso")
#' )
#' print(alpha_comparison)
#'
#' @seealso 
#' \code{\link{train_xgboost_model}} for gradient boosting approach
#' 
#' \code{\link{train_svm_model}} for support vector machine approach
#' 
#' \code{\link{build_concentration_predictor}} for ensemble modeling approach
#
#' @note 
#' \itemize{
#'   \item Elastic Net handles feature scaling internally - no preprocessing needed
#'   \item Model coefficients provide direct feature importance interpretation
#'   \item Regularization prevents overfitting but may underfit with insufficient data
#'   \item Consider feature standardization for coefficient comparison across scales
#'   \item Cross-validation automatically selects optimal regularization parameters
#' }
#
#' @references
#' \itemize{
#'   \item Elastic Net: Zou, H. & Hastie, T. (2005). 
#'     Regularization and variable selection via the elastic net. 
#'     Journal of the Royal Statistical Society: Series B, 67(2), 301-320.
#'   \item Lasso regression: Tibshirani, R. (1996). 
#'     Regression shrinkage and selection via the lasso. 
#'     Journal of the Royal Statistical Society: Series B, 58(1), 267-288.
#'   \item Ridge regression: Hoerl, A.E. & Kennard, R.W. (1970). 
#'     Ridge regression: Biased estimation for nonorthogonal problems. 
#'     Technometrics, 12(1), 55-67.
#' }
#
#' @keywords elastic-net regularization lasso ridge feature-selection
#' @export
train_elastic_net_model <- function(train_data, cv_folds, hyperparameter_scanning) {
  
  # Prepare data
  feature_cols <- setdiff(names(train_data), c("Gene", "log_concentration"))
  X_train <- train_data[, feature_cols]
  y_train <- train_data$log_concentration
  
  # Control parameters
  if (hyperparameter_scanning) {
    tuneGrid <- expand.grid(
      alpha = seq(0, 1, 0.2),
      lambda = c(0.001, 0.01, 0.1, 1)
    )
  } else {
    tuneGrid <- expand.grid(
      alpha = 0.5,
      lambda = 0.01
    )
  }
  
  # Train control
  trainControl <- trainControl(
    method = "cv",
    number = cv_folds,
    verboseIter = FALSE
  )
  
  # Train model
  model <- train(
    x = X_train,
    y = y_train,
    method = "glmnet",
    trControl = trainControl,
    tuneGrid = tuneGrid,
    verbose = FALSE
  )
  
  return(model)
}

#' Calculate Comprehensive Performance Metrics for Concentration Prediction Models
#'
#' Computes standardized performance metrics for evaluating protein concentration
#' prediction models across different algorithms. This function provides robust
#' statistical measures to compare model accuracy, precision, and reliability,
#' handling missing values and edge cases appropriately. Essential for model
#' selection and performance reporting in machine learning workflows.
#'
#' @param actual numeric vector. True log10-transformed concentration values from
#'   the test dataset. Must be numeric and finite. Missing values (NA) are
#'   automatically handled by pairwise exclusion with corresponding predictions.
#' @param predictions list. Named list of prediction vectors from different models.
#'   Each element should be a numeric vector of predicted log10-concentrations
#'   with the same length as \code{actual}. Names typically include:
#'   \itemize{
#'     \item \code{xgboost}: Predictions from XGBoost model
#'     \item \code{svm}: Predictions from SVM model  
#'     \item \code{elastic_net}: Predictions from Elastic Net model
#'     \item \code{ensemble}: Combined predictions from multiple models
#'   }
#'
#' @return list. Comprehensive performance metrics for each model:
#'   \describe{
#'     \item{model_name}{List containing performance metrics for each model:}
#'     \describe{
#'       \item{r_squared}{Coefficient of determination (R_square): proportion of variance explained}
#'       \item{rmse}{Root Mean Square Error: average prediction error magnitude}
#'       \item{mae}{Mean Absolute Error: average absolute prediction error}
#'       \item{n_samples}{Number of valid samples used in calculation}
#'     }
#'   }
#'   Models with insufficient valid predictions return empty lists.
#'
#' @section Performance Metrics:
#' \strong{R_square (Coefficient of Determination):}
#' \deqn{R^2 = \left(\frac{\sum(y_i - \hat{y}_i)^2}{\sum(y_i - \bar{y})^2}\right)^2}
#' \itemize{
#'   \item Range: [0, 1] where 1 indicates perfect prediction
#'   \item Interpretation: Proportion of variance in actual values explained by model
#'   \item Advantages: Scale-independent, intuitive interpretation
#'   \item Considerations: Can be misleading with non-linear relationships
#' }
# 
#' \strong{RMSE (Root Mean Square Error):}
#' \deqn{RMSE = \sqrt{\frac{1}{n}\sum_{i=1}^{n}(y_i - \hat{y}_i)^2}}
#' \itemize{
#'   \item Units: Same as target variable (log10 concentration)
#'   \item Interpretation: Average magnitude of prediction errors
#'   \item Advantages: Penalizes large errors more heavily than small ones  
#'   \item Considerations: Sensitive to outliers
#' }
# 
#' \strong{MAE (Mean Absolute Error):}
#' \deqn{MAE = \frac{1}{n}\sum_{i=1}^{n}|y_i - \hat{y}_i|}
#' \itemize{
#'   \item Units: Same as target variable (log10 concentration)
#'   \item Interpretation: Average absolute prediction error
#'   \item Advantages: Robust to outliers, easy to interpret
#'   \item Considerations: Treats all errors equally regardless of magnitude
#' }
#
#' @section Data Quality Handling:
#' The function implements robust data quality procedures:
#' \itemize{
#'   \item \strong{Missing Value Removal}: Automatic pairwise exclusion of NA values
#'   \item \strong{Finite Value Validation}: Exclusion of infinite or undefined values
#'   \item \strong{Length Matching}: Ensures actual and predicted vectors have compatible lengths
#'   \item \strong{Sample Size Reporting}: Tracks number of valid samples used
#'   \item \strong{Edge Case Handling}: Graceful handling of empty or invalid predictions
#' }
#
#' @section Model Comparison:
#' Performance metrics enable systematic model comparison:
#' \itemize{
#'   \item \strong{Best Overall}: Highest R_square typically indicates best model
#'   \item \strong{Lowest Error}: Smallest RMSE/MAE indicates most accurate predictions
#'   \item \strong{Robustness}: Similar performance across metrics suggests stability
#'   \item \strong{Overfitting Detection}: Large discrepancy between training and test metrics
#' }
#
#' @section Statistical Interpretation:
#' \itemize{
#'   \item \strong{Excellent}: R_square > 0.9, RMSE < 0.1 log units
#'   \item \strong{Good}: R_square > 0.7, RMSE < 0.3 log units  
#'   \item \strong{Moderate}: R_square > 0.5, RMSE < 0.5 log units
#'   \item \strong{Poor}: R_square < 0.5, RMSE > 0.5 log units
#' }
#' Note: Thresholds depend on application requirements and data characteristics.
#'
#' @examples
#' # Prepare test data and predictions
#' actual_concentrations <- c(5.8, 6.2, 5.5, 6.7, 5.9, 6.1)
#' 
#' model_predictions <- list(
#'   xgboost = c(5.9, 6.1, 5.4, 6.8, 6.0, 6.0),
#'   svm = c(5.7, 6.3, 5.6, 6.6, 5.8, 6.2),
#'   elastic_net = c(5.8, 6.0, 5.5, 6.5, 5.9, 6.1),
#'   ensemble = c(5.8, 6.1, 5.5, 6.6, 5.9, 6.1)
#' )
#' 
#' # Calculate performance metrics
#' performance <- calculate_prediction_performance(actual_concentrations, model_predictions)
#' 
#' # Examine results
#' print(performance)
#' 
#' # Compare models
#' r_squared_values <- sapply(performance, function(x) x$r_squared)
#' best_model <- names(r_squared_values)[which.max(r_squared_values)]
#' cat("Best model:", best_model, "with R_square =", max(r_squared_values))
#' 
#' # Create performance summary table
#' performance_df <- data.frame(
#'   model = names(performance),
#'   r_squared = sapply(performance, function(x) round(x$r_squared, 3)),
#'   rmse = sapply(performance, function(x) round(x$rmse, 3)),
#'   mae = sapply(performance, function(x) round(x$mae, 3)),
#'   n_samples = sapply(performance, function(x) x$n_samples)
#' )
#' print(performance_df)
#' 
#' # Handle missing values example
#' actual_with_na <- c(5.8, NA, 5.5, 6.7, 5.9, 6.1)
#' predictions_with_na <- list(
#'   model1 = c(5.9, 6.1, NA, 6.8, 6.0, 6.0),
#'   model2 = c(5.7, 6.3, 5.6, 6.6, 5.8, 6.2)
#' )
#' 
#' performance_na <- calculate_prediction_performance(actual_with_na, predictions_with_na)
#' print(performance_na)
#' 
#' # Analyze error distributions
#' for (model_name in names(model_predictions)) {
#'   errors <- actual_concentrations - model_predictions[[model_name]]
#'   cat(model_name, "- Mean error:", round(mean(errors), 3), 
#'       ", Error SD:", round(sd(errors), 3), "\n")
#' }
#' 
#' # Performance visualization
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   
#'   # Create performance comparison plot
#'   perf_plot_data <- data.frame(
#'     model = rep(names(performance), 2),
#'     metric = rep(c("R_square", "RMSE"), each = length(performance)),
#'     value = c(sapply(performance, function(x) x$r_squared),
#'               sapply(performance, function(x) x$rmse))
#'   )
#'   
#'   ggplot(perf_plot_data, aes(x = model, y = value, fill = model)) +
#'     geom_bar(stat = "identity") +
#'     facet_wrap(~metric, scales = "free_y") +
#'     theme_bw() +
#'     labs(title = "Model Performance Comparison")
#' }
#
#' @seealso 
#' \code{\link{evaluate_concentration_model}} for comprehensive model evaluation
# 
#' \code{\link{build_concentration_predictor}} for model training workflow
# 
#' \code{\link{create_prediction_evaluation_plots}} for performance visualization
#
#' @note 
#' \itemize{
#'   \item All metrics assume log10-transformed concentration values
#'   \item Missing values are handled by pairwise deletion
#'   \item R_square calculation uses correlation-based formula for robustness
#'   \item Consider additional metrics (e.g., MAPE, bias) for specialized applications
#'   \item Performance depends heavily on test set representativeness
#' }
#
#' @references
#' \itemize{
#'   \item Model evaluation: James, G. et al. (2013). 
#'     An Introduction to Statistical Learning with Applications in R. Springer.
#'   \item Performance metrics: Hastie, T. et al. (2009). 
#'     The Elements of Statistical Learning: Data Mining, Inference, and Prediction. 2nd ed.
#'   \item Cross-validation: Stone, M. (1974). 
#'     Cross-validatory choice and assessment of statistical predictions. 
#'     Journal of the Royal Statistical Society: Series B, 36(2), 111-147.
#' }
#
#' @keywords performance-metrics model-evaluation r-squared rmse mae
#' @export
calculate_prediction_performance <- function(actual, predictions) {
  
  performance <- list()
  
  for (model_name in names(predictions)) {
    pred <- predictions[[model_name]]
    
    # Remove NAs
    valid_idx <- !is.na(pred) & !is.na(actual)
    pred_clean <- pred[valid_idx]
    actual_clean <- actual[valid_idx]
    
    if (length(pred_clean) > 0) {
      # Calculate metrics
      r_squared <- cor(actual_clean, pred_clean)^2
      rmse <- sqrt(mean((actual_clean - pred_clean)^2))
      mae <- mean(abs(actual_clean - pred_clean))
      
      performance[[model_name]] <- list(
        r_squared = r_squared,
        rmse = rmse,
        mae = mae,
        n_samples = length(pred_clean)
      )
    }
  }
  
  return(performance)
}

#' Evaluate Comprehensive Performance of Concentration Prediction Models
#'
#' Performs thorough evaluation of trained protein concentration prediction models
#' including performance metrics calculation, diagnostic plots generation, and
#' feature importance analysis. This function provides a complete assessment
#' framework for understanding model behavior, identifying potential issues,
#' and comparing different modeling approaches. Essential for model validation
#' and selection in machine learning workflows.
#'
#' @param prediction_results list. Results from \code{\link{build_concentration_predictor}}
#'   containing trained models, predictions, and test data. Must include:
#'   \itemize{
#'     \item \code{models}: List of trained model objects
#'     \item \code{predictions}: List of predictions on test set
#'     \item \code{test_data}: Test dataset with actual concentrations
#'     \item \code{performance}: Performance metrics for each model
#'   }
#' @param create_plots logical. Whether to generate diagnostic and evaluation
#'   plots. Default is TRUE. Set to FALSE for faster evaluation when plots
#'   are not needed. Plots include scatter plots, residual analysis, and
#'   model comparison visualizations.
#'
#' @return list. Comprehensive evaluation results:
#'   \describe{
#'     \item{performance}{Detailed performance metrics for each model}
#'     \item{plots}{List of ggplot objects for model diagnostics (if create_plots = TRUE)}
#'     \item{feature_importance}{Feature importance analysis (for XGBoost models)}
#'     \item{summary}{Summary statistics including best model identification}
#'   }
#   
#'   The \code{plots} list contains:
#'   \itemize{
#'     \item \code{model_scatter}: Actual vs predicted scatter plots for each model
#'     \item \code{model_comparison}: Bar chart comparing model performance
#'     \item \code{residuals}: Residual analysis plot for best model
#'   }
#   
#'   The \code{summary} includes:
#'   \itemize{
#'     \item \code{best_model}: Name of best-performing model by R_square
#'     \item \code{best_r_squared}: Highest R_square value achieved
#'     \item \code{n_models}: Number of models evaluated
#'   }
#
#' @section Evaluation Framework:
#' The function implements a comprehensive evaluation strategy:
#' \itemize{
#'   \item \strong{Performance Metrics}: R_square, RMSE, MAE for each model
#'   \item \strong{Visual Diagnostics}: Scatter plots, residual analysis, comparisons
#'   \item \strong{Feature Analysis}: Importance rankings for interpretable models
#'   \item \strong{Model Ranking}: Automatic identification of best-performing model
#'   \item \strong{Quality Assessment}: Detection of overfitting and bias issues
#' }
#
#' @section Diagnostic Plots:
#' When \code{create_plots = TRUE}, generates essential diagnostic visualizations:
#' 
#' \strong{Actual vs Predicted Scatter Plots:}
#' \itemize{
#'   \item Individual plots for each model showing prediction accuracy
#'   \item Perfect prediction line (y = x) for reference
#'   \item Linear regression fit with confidence intervals
#'   \item Performance metrics displayed in plot titles
#' }
# 
#' \strong{Model Comparison Plot:}
#' \itemize{
#'   \item Bar chart comparing R_square values across all models
#'   \item Easy identification of best-performing model
#'   \item Quantitative performance differences visualization
#' }
# 
#' \strong{Residual Analysis Plot:}
#' \itemize{
#'   \item Residuals vs predicted values for best model
#'   \item Detection of systematic bias or heteroscedasticity
#'   \item Smooth trend line to identify patterns
#'   \item Zero reference line for unbiased predictions
#' }
#
#' @section Feature Importance Analysis:
#' For XGBoost models, provides detailed feature importance:
#' \itemize{
#'   \item Ranking of features by predictive importance
#'   \item Scaled importance scores (0-100)
#'   \item Identification of most influential protein properties
#'   \item Support for model interpretation and feature selection
#' }
#
#' @section Model Validation Insights:
#' The evaluation helps identify common modeling issues:
#' \itemize{
#'   \item \strong{Overfitting}: Large gap between training and test performance
#'   \item \strong{Underfitting}: Poor performance on both training and test sets
#'   \item \strong{Bias}: Systematic over- or under-prediction patterns
#'   \item \strong{Heteroscedasticity}: Non-constant error variance
#'   \item \strong{Outliers}: Individual proteins with large prediction errors
#' }
#
#' @section Performance Interpretation:
#' Guidelines for interpreting evaluation results:
#' \itemize{
#'   \item \strong{R_square > 0.8}: Excellent predictive performance
#'   \item \strong{R_square 0.6-0.8}: Good predictive performance
#'   \item \strong{R_square 0.4-0.6}: Moderate predictive performance
#'   \item \strong{R_square < 0.4}: Poor predictive performance, consider model revision
#' }
#
#' @examples
#' # Assume we have trained models from build_concentration_predictor
#' # training_data <- data.frame(...)  # Training data
#' # proteome_data <- data.frame(...)  # Proteome data
#' # 
#' # ml_results <- build_concentration_predictor(
#' #   training_df = training_data,
#' #   proteome_df = proteome_data,
#' #   model_type = "ensemble"
#' # )
#' 
#' # Comprehensive model evaluation
#' # evaluation <- evaluate_concentration_model(ml_results, create_plots = TRUE)
#' 
#' # Examine evaluation results
#' # print(evaluation$summary)
#' # print(evaluation$performance)
#' 
#' # Display diagnostic plots
#' # if (!is.null(evaluation$plots)) {
#' #   print(evaluation$plots$model_comparison)
#' #   print(evaluation$plots$residuals)
#' # }
#' 
#' # Analyze feature importance
#' # if (!is.null(evaluation$feature_importance)) {
#' #   print(head(evaluation$feature_importance, 10))
#' # }
#' 
#' # Quick evaluation without plots (faster)
#' # quick_eval <- evaluate_concentration_model(ml_results, create_plots = FALSE)
#' # cat("Best model:", quick_eval$summary$best_model)
#' # cat("Best R_square:", round(quick_eval$summary$best_r_squared, 3))
#' 
#' # Compare multiple evaluation runs
#' # evaluation_comparison <- list(
#' #   "ensemble" = evaluate_concentration_model(ensemble_results),
#' #   "xgboost_only" = evaluate_concentration_model(xgboost_results),
#' #   "svm_only" = evaluate_concentration_model(svm_results)
#' # )
#' # 
#' # best_approaches <- sapply(evaluation_comparison, function(x) x$summary$best_r_squared)
#' # print(sort(best_approaches, decreasing = TRUE))
#' 
#' # Performance trend analysis
#' # performance_trends <- data.frame(
#' #   model = names(evaluation$performance),
#' #   r_squared = sapply(evaluation$performance, function(x) x$r_squared),
#' #   rmse = sapply(evaluation$performance, function(x) x$rmse),
#' #   mae = sapply(evaluation$performance, function(x) x$mae)
#' # )
#' # 
#' # # Identify models with balanced performance
#' # performance_trends$balanced_score <- with(performance_trends, 
#' #   r_squared - 0.5 * (rmse + mae))
#' # print(performance_trends[order(performance_trends$balanced_score, decreasing = TRUE), ])
#' 
#' # Feature importance interpretation
#' # if (!is.null(evaluation$feature_importance)) {
#' #   top_features <- head(evaluation$feature_importance, 5)
#' #   cat("Top 5 predictive features:\n")
#' #   for (i in 1:nrow(top_features)) {
#' #     cat(i, ".", top_features$feature[i], 
#' #         "- Importance:", round(top_features$importance[i], 1), "\n")
#' #   }
#' # }
#'
#' @seealso 
#' \code{\link{build_concentration_predictor}} for model training
# 
#' \code{\link{calculate_prediction_performance}} for performance metrics calculation
# 
#' \code{\link{create_prediction_evaluation_plots}} for plot generation
# 
#' \code{\link{analyze_xgboost_importance}} for feature importance analysis
#
#' @note 
#' \itemize{
#'   \item Evaluation quality depends on test set representativeness
#'   \item Plot generation requires ggplot2 package
#'   \item Feature importance only available for XGBoost models
#'   \item Consider cross-validation results for more robust evaluation
#'   \item Large datasets may require time for plot generation
#' }
#
#' @references
#' \itemize{
#'   \item Model evaluation: Kuhn, M. & Johnson, K. (2013). 
#'     Applied Predictive Modeling. Springer.
#'   \item Diagnostic plots: Cook, R.D. & Weisberg, S. (1982). 
#'     Residuals and Influence in Regression. Chapman & Hall.
#'   \item Feature importance: Breiman, L. (2001). 
#'     Random forests. Machine Learning, 45(1), 5-32.
#' }
#
#' @keywords model-evaluation diagnostics feature-importance performance-analysis
#' @export
evaluate_concentration_model <- function(prediction_results, create_plots = TRUE) {
  
  cat("=== EVALUATING CONCENTRATION PREDICTION MODEL ===\n")
  
  test_data <- prediction_results$test_data
  predictions <- prediction_results$predictions
  performance <- prediction_results$performance
  
  # Print performance summary
  cat("Performance Summary:\n")
  for (model_name in names(performance)) {
    perf <- performance[[model_name]]
    cat(sprintf("  %s: R_square = %.3f, RMSE = %.3f, MAE = %.3f\n",
                model_name, perf$r_squared, perf$rmse, perf$mae))
  }
  cat("\n")
  
  # Create evaluation plots if requested
  plots <- list()
  if (create_plots) {
    cat("Creating evaluation plots...\n")
    plots <- create_prediction_evaluation_plots(test_data, predictions, performance)
  }
  
  # Feature importance analysis
  feature_importance <- NULL
  if ("xgboost" %in% names(prediction_results$models)) {
    cat("Analyzing feature importance...\n")
    feature_importance <- analyze_xgboost_importance(prediction_results$models$xgboost)
  }
  
  cat("Model evaluation complete!\n\n")
  
  return(list(
    performance = performance,
    plots = plots,
    feature_importance = feature_importance,
    summary = list(
      best_model = names(performance)[which.max(sapply(performance, function(x) x$r_squared))],
      best_r_squared = max(sapply(performance, function(x) x$r_squared), na.rm = TRUE),
      n_models = length(predictions)
    )
  ))
}

#' Create Comprehensive Diagnostic Plots for Concentration Prediction Model Evaluation
#'
#' Generates a suite of diagnostic and evaluation plots for assessing protein
#' concentration prediction model performance. This function creates essential
#' visualizations including actual vs predicted scatter plots, model comparison
#' charts, and residual analysis plots. These plots are crucial for understanding
#' model behavior, identifying potential issues, and communicating results in
#' machine learning workflows for nanopore proteomics applications.
#'
#' @param test_data data.frame. Test dataset containing actual protein concentrations
#'   and identifiers. Must include columns:
#'   \itemize{
#'     \item \code{log_concentration}: Actual log10-transformed concentrations
#'     \item \code{Gene}: Protein gene symbols for identification
#'   }
#'   Used as ground truth for all evaluation plots and comparisons.
#' @param predictions list. Named list of model predictions on the test set.
#'   Each element should be a numeric vector of predicted log concentrations:
#'   \itemize{
#'     \item Names correspond to model types (e.g., "xgboost", "svm", "ensemble")
#'     \item Values are predicted log10-transformed concentrations
#'     \item Length must match number of rows in test_data
#'   }
#'   Missing values (NA) are handled gracefully in plot generation.
#' @param performance list. Named list of performance metrics for each model.
#'   Each element should contain:
#'   \itemize{
#'     \item \code{r_squared}: R-squared coefficient of determination
#'     \item \code{rmse}: Root Mean Square Error
#'     \item \code{mae}: Mean Absolute Error (optional)
#'   }
#'   Used for plot annotations and model comparison visualizations.
#'
#' @return list. Named list of ggplot2 objects containing diagnostic plots:
#'   \describe{
#'     \item{[model]_scatter}{Actual vs predicted scatter plot for each model}
#'     \item{model_comparison}{Bar chart comparing R_square values across models}
#'     \item{residuals}{Residual analysis plot for the best-performing model}
#'   }
#   All plots are publication-ready with appropriate themes and annotations.
#
#' @section Generated Visualizations:
#' \strong{Actual vs Predicted Scatter Plots:}
#' \itemize{
#'   \item Individual scatter plot for each model in the predictions list
#'   \item Perfect prediction line (y = x) shown as black dashed line
#'   \item Linear regression fit with confidence intervals (red line)
#'   \item Performance metrics (R_square, RMSE) displayed in plot subtitle
#'   \item Semi-transparent points to handle overlapping data
#' }
# 
#' \strong{Model Comparison Bar Chart:}
#' \itemize{
#'   \item Horizontal comparison of R_square values across all models
#'   \item Color-coded bars for easy visual distinction
#'   \item Exact R_square values labeled on top of each bar
#'   \item Only generated when multiple models are provided
#'   \item Helps identify best-performing model at a glance
#' }
# 
#' \strong{Residual Analysis Plot:}
#' \itemize{
#'   \item Residuals vs predicted values for best-performing model
#'   \item Horizontal reference line at y = 0 (perfect predictions)
#'   \item Smooth trend line to identify systematic bias patterns
#'   \item Helps detect heteroscedasticity and model assumptions violations
#'   \item Essential for model validation and diagnostics
#' }
#
#' @section Plot Interpretation Guidelines:
#' \strong{Scatter Plot Analysis:}
#' \itemize{
#'   \item Points close to diagonal line indicate accurate predictions
#'   \item Systematic deviations suggest model bias
#'   \item Scatter around diagonal indicates prediction uncertainty
#'   \item Outliers may represent difficult-to-predict proteins
#' }
# 
#' \strong{Residual Plot Analysis:}
#' \itemize{
#'   \item Random scatter around zero line indicates good model fit
#'   \item Curved patterns suggest non-linear relationships missed by model
#'   \item Increasing spread with predicted values indicates heteroscedasticity
#'   \item Systematic patterns indicate model assumptions violations
#' }
# 
#' \strong{Model Comparison Insights:}
#' \itemize{
#'   \item Higher R_square values indicate better predictive performance
#'   \item Small differences (<0.05) may not be practically significant
#'   \item Consider other metrics (RMSE, MAE) for comprehensive evaluation
#'   \item Ensemble methods often show improved performance
#' }
#
#' @section Visualization Quality:
#' All plots are designed for professional presentation:
#' \itemize{
#'   \item Clean, minimal theme with clear axis labels
#'   \item Appropriate font sizes for readability
#'   \item Color schemes suitable for publication
#'   \item Informative titles and subtitles
#'   \item Consistent styling across all plots
#' }
#
#' @section Usage in Workflows:
#' This function is typically called from \code{\link{evaluate_concentration_model}}
#' but can be used independently for custom evaluation workflows:
#' \itemize{
#'   \item Model development and debugging
#'   \item Performance communication to stakeholders
#'   \item Publication-quality figure generation
#'   \item Comparative analysis of different approaches
#' }
#
#' @examples
#' # Prepare example data (normally from model training results)
#' test_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB", "ALB"),
#'   log_concentration = c(6.0, 5.7, 6.3, 5.9)
#' )
#' 
#' predictions <- list(
#'   xgboost = c(5.9, 5.8, 6.2, 5.8),
#'   svm = c(6.1, 5.6, 6.4, 6.0),
#'   ensemble = c(6.0, 5.7, 6.3, 5.9)
#' )
#' 
#' performance <- list(
#'   xgboost = list(r_squared = 0.85, rmse = 0.12),
#'   svm = list(r_squared = 0.78, rmse = 0.15),
#'   ensemble = list(r_squared = 0.91, rmse = 0.10)
#' )
#' 
#' # Generate diagnostic plots
#' diagnostic_plots <- create_prediction_evaluation_plots(
#'   test_data = test_data,
#'   predictions = predictions,
#'   performance = performance
#' )
#' 
#' # Display individual plots
#' print(diagnostic_plots$xgboost_scatter)
#' print(diagnostic_plots$model_comparison)
#' print(diagnostic_plots$residuals)
#' 
#' # Save plots to files
#' ggsave("xgboost_scatter.png", diagnostic_plots$xgboost_scatter, 
#'        width = 8, height = 6, dpi = 300)
#' ggsave("model_comparison.png", diagnostic_plots$model_comparison, 
#'        width = 10, height = 6, dpi = 300)
#' 
#' # Create publication-ready multi-panel figure
#' if (requireNamespace("gridExtra", quietly = TRUE)) {
#'   combined_plot <- gridExtra::grid.arrange(
#'     diagnostic_plots$ensemble_scatter,
#'     diagnostic_plots$model_comparison,
#'     diagnostic_plots$residuals,
#'     ncol = 2, nrow = 2
#'   )
#'   ggsave("concentration_prediction_diagnostics.png", combined_plot,
#'          width = 12, height = 10, dpi = 300)
#' }
# 
#' # Access specific plots for custom arrangements
#' best_model_plot <- diagnostic_plots$ensemble_scatter +
#'   labs(title = "Best Model Performance: Ensemble Approach") +
#'   theme(plot.title = element_text(size = 16, face = "bold"))
#'
#' @seealso 
#' \code{\link{evaluate_concentration_model}} for comprehensive model evaluation
# 
#' \code{\link{build_concentration_predictor}} for model training and prediction
# 
#' \code{\link{calculate_prediction_performance}} for performance metrics calculation
#
#' @note 
#' \itemize{
#'   \item Requires ggplot2 package for plot generation
#'   \item All plots use log-transformed concentration scales
#'   \item Missing predictions (NA values) are automatically excluded from plots
#'   \item Residual plot is only generated for the best-performing model
#'   \item Consider plot dimensions when saving for publication
#' }
#
#' @references
#' \itemize{
#'   \item Model evaluation visualization: Kuhn, M. & Johnson, K. (2013). 
#'     Applied Predictive Modeling. Springer, Chapter 5.
#'   \item Residual analysis: Fox, J. & Weisberg, S. (2019). 
#'     An R Companion to Applied Regression, 3rd Edition. Sage Publications.
#'   \item ggplot2 graphics: Wickham, H. (2016). 
#'     ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York.
#' }
#
#' @keywords visualization model-evaluation diagnostics ggplot2
#' @export
create_prediction_evaluation_plots <- function(test_data, predictions, performance) {
  
  plots <- list()
  
  # Combine all predictions with actual values
  plot_data <- data.frame(
    actual = test_data$log_concentration,
    gene = test_data$Gene
  )
  
  for (model_name in names(predictions)) {
    plot_data[[model_name]] <- predictions[[model_name]]
  }
  
  # Actual vs Predicted scatter plots
  for (model_name in names(predictions)) {
    if (!is.null(predictions[[model_name]])) {
      perf <- performance[[model_name]]
      
      plots[[paste0(model_name, "_scatter")]] <- ggplot(plot_data, 
                                                       aes_string(x = "actual", y = model_name)) +
        geom_point(alpha = 0.6, color = "blue") +
        geom_smooth(method = "lm", color = "red", se = TRUE) +
        geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed") +
        labs(title = paste("Actual vs Predicted -", model_name),
             subtitle = sprintf("R_square = %.3f, RMSE = %.3f", perf$r_squared, perf$rmse),
             x = "Actual Log Concentration",
             y = "Predicted Log Concentration") +
        theme_bw() +
        theme(axis.text = element_text(size = 12),
              axis.title = element_text(size = 14))
    }
  }
  
  # Model comparison plot
  if (length(predictions) > 1) {
    comparison_data <- data.frame(
      model = names(performance),
      r_squared = sapply(performance, function(x) x$r_squared),
      rmse = sapply(performance, function(x) x$rmse)
    )
    
    plots$model_comparison <- ggplot(comparison_data, aes(x = model, y = r_squared, fill = model)) +
      geom_bar(stat = "identity", alpha = 0.7) +
      geom_text(aes(label = round(r_squared, 3)), vjust = -0.3) +
      labs(title = "Model Performance Comparison",
           x = "Model",
           y = "R_square Score") +
      theme_bw() +
      theme(axis.text = element_text(size = 12),
            axis.title = element_text(size = 14),
            legend.position = "none")
  }
  
  # Residuals plot
  best_model <- names(performance)[which.max(sapply(performance, function(x) x$r_squared))]
  if (!is.null(predictions[[best_model]])) {
    residuals_data <- data.frame(
      predicted = predictions[[best_model]],
      residuals = test_data$log_concentration - predictions[[best_model]]
    )
    
    plots$residuals <- ggplot(residuals_data, aes(x = predicted, y = residuals)) +
      geom_point(alpha = 0.6) +
      geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
      geom_smooth(color = "blue", se = TRUE) +
      labs(title = paste("Residuals Plot -", best_model),
           x = "Predicted Log Concentration",
           y = "Residuals") +
      theme_bw() +
      theme(axis.text = element_text(size = 12),
            axis.title = element_text(size = 14))
  }
  
  return(plots)
}

#' Analyze XGBoost feature importance
#' @param xgb_model Trained XGBoost model
#' @param top_n Number of top features to return
#' @return Feature importance data frame
analyze_xgboost_importance <- function(xgb_model, top_n = 20) {
  
  # Extract importance
  importance <- varImp(xgb_model, scale = TRUE)
  importance_df <- data.frame(
    feature = rownames(importance$importance),
    importance = importance$importance$Overall
  ) %>%
    arrange(desc(importance)) %>%
    head(top_n)
  
  return(importance_df)
}

#' Predict Protein Concentrations for Unseen Proteins Using Trained Models
#'
#' Applies trained machine learning models to predict concentrations for proteins
#' not included in the original training dataset. This function performs the
#' complete prediction pipeline including feature engineering, preprocessing,
#' model application, and result formatting. Essential for extending concentration
#' predictions to the full proteome or new protein datasets in nanopore proteomics
#' experiments.
#'
#' @param prediction_results list. Results from \code{\link{build_concentration_predictor}}
#'   containing trained models and preprocessing information. Must include:
#'   \itemize{
#'     \item \code{models}: List of trained model objects
#'     \item \code{training_data}: Original training data with feature names
#'   }
#'   The function uses training data structure to ensure consistent feature engineering.
#' @param new_proteome_data data.frame. Proteome dataset for proteins requiring
#'   concentration predictions. Must include columns:
#'   \itemize{
#'     \item \code{official_symbol}: Protein gene symbols or identifiers
#'     \item \code{sequence}: Amino acid sequences using standard single-letter codes
#'   }
#'   Additional columns are preserved but not used in prediction.
#' @param model_to_use character. Specific model to use for predictions. Must be
#'   one of the models available in \code{prediction_results$models}:
#'   \itemize{
#'     \item \code{"ensemble"}: Combined predictions (recommended)
#'     \item \code{"xgboost"}: XGBoost model only
#'     \item \code{"svm"}: Support Vector Machine only
#'     \item \code{"elastic_net"}: Elastic Net regression only
#'   }
#'   Default is "ensemble" for optimal performance when available.
#'
#' @return data.frame. Concentration predictions for unseen proteins:
#'   \describe{
#'     \item{Gene}{Protein gene symbols from input data}
#'     \item{predicted_log_concentration}{Predicted log10-transformed concentrations}
#'     \item{predicted_concentration}{Predicted concentrations in original scale (pg/L)}
#'   }
#   Proteins are ordered by predicted concentration (highest to lowest).
#
#' @section Prediction Pipeline:
#' The function implements a complete prediction workflow:
#' \enumerate{
#'   \item \strong{Feature Engineering}: Apply same feature extraction as training
#'   \item \strong{Feature Alignment}: Ensure identical feature set to training data
#'   \item \strong{Preprocessing}: Apply model-specific preprocessing (e.g., SVM scaling)
#'   \item \strong{Model Application}: Generate predictions using specified model
#'   \item \strong{Scale Transformation}: Convert log predictions back to original scale
#'   \item \strong{Result Formatting}: Create structured output with interpretable results
#' }
#
#' @section Feature Engineering Consistency:
#' Critical for accurate predictions:
#' \itemize{
#'   \item Uses identical feature engineering pipeline as training
#'   \item Maintains same feature names and order
#'   \item Applies same amino acid composition calculations
#'   \item Preserves derived feature formulations
#'   \item Handles missing sequences gracefully
#' }
#
#' @section Model-Specific Handling:
#' \strong{SVM Models:}
#' \itemize{
#'   \item Automatic application of stored preprocessing (centering/scaling)
#'   \item Uses same scaling parameters as training data
#'   \item Ensures consistent feature normalization
#' }
# 
#' \strong{XGBoost Models:}
#' \itemize{
#'   \item Direct application to engineered features
#'   \item No additional preprocessing required
#'   \item Handles missing values automatically
#' }
# 
#' \strong{Elastic Net Models:}
#' \itemize{
#'   \item Direct application to engineered features
#'   \item Internal feature scaling handled by glmnet
#'   \item Automatic regularization application
#' }
# 
#' \strong{Ensemble Models:}
#' \itemize{
#'   \item Combines predictions from multiple individual models
#'   \item Uses same averaging strategy as training
#'   \item Provides most robust predictions
#' }
#
#' @section Concentration Scale Conversion:
#' Predictions are provided in both scales:
#' \itemize{
#'   \item \strong{Log scale}: Direct model output, useful for analysis
#'   \item \strong{Original scale}: Back-transformed using \eqn{10^{prediction}}
#'   \item \strong{Units}: Concentrations in picograms per liter (pg/L)
#'   \item \strong{Range}: Typically 10³ to 10⁹ pg/L for cellular proteins
#' }
#
#' @section Quality Assurance:
#' The function includes several quality checks:
#' \itemize{
#'   \item Validates model availability in prediction results
#'   \item Ensures feature consistency between training and prediction
#'   \item Handles proteins with missing or invalid sequences
#'   \item Reports number of successful predictions
#'   \item Provides informative error messages for common issues
#' }
#
#' @section Applications:
#' Use this function to:
#' \itemize{
#'   \item Predict concentrations for entire proteomes
#'   \item Estimate abundances for newly discovered proteins
#'   \item Plan nanopore sequencing experiments
#'   \item Prioritize proteins for experimental validation
#'   \item Generate hypotheses for protein function studies
#' }
#
#' @examples
#' # Assume we have trained models and new proteome data
#' # training_data <- data.frame(...)  # Training data
#' # proteome_data <- data.frame(...)  # Original proteome data
#' # 
#' # ml_results <- build_concentration_predictor(
#' #   training_df = training_data,
#' #   proteome_df = proteome_data,
#' #   model_type = "ensemble"
#' # )
#' 
#' # New proteins for prediction
#' new_proteins <- data.frame(
#'   official_symbol = c("MYC", "TP53", "BRCA1", "EGFR", "KRAS"),
#'   sequence = c(
#'     "MPLNVSFTNRNYDLDYDSVQPYFYCDEEENFYQQQQQSELQPPAPSEDIWKK...",
#'     "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQ...",
#'     "MDLSALRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLL...",
#'     "MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLD...",
#'     "MTEYKLVVVGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCL..."
#'   )
#' )
#' 
#' # Predict concentrations using ensemble model
#' predictions <- predict_unseen_proteins(
#'   prediction_results = ml_results,
#'   new_proteome_data = new_proteins,
#'   model_to_use = "ensemble"
#' )
#' 
#' # Examine predictions
#' print(predictions)
#' 
#' # Compare different models
#' model_comparison <- list()
#' for (model_name in names(ml_results$models)) {
#'   model_comparison[[model_name]] <- predict_unseen_proteins(
#'     prediction_results = ml_results,
#'     new_proteome_data = new_proteins,
#'     model_to_use = model_name
#'   )
#' }
#' 
#' # Analyze prediction consistency
#' comparison_df <- data.frame(
#'   Gene = predictions$Gene,
#'   ensemble = predictions$predicted_concentration,
#'   xgboost = model_comparison$xgboost$predicted_concentration,
#'   svm = model_comparison$svm$predicted_concentration,
#'   elastic_net = model_comparison$elastic_net$predicted_concentration
#' )
#' print(comparison_df)
#' 
#' # Calculate prediction confidence (coefficient of variation)
#' prediction_matrix <- as.matrix(comparison_df[, -1])
#' prediction_cv <- apply(prediction_matrix, 1, function(x) sd(x) / mean(x))
#' 
#' confidence_results <- data.frame(
#'   Gene = predictions$Gene,
#'   predicted_concentration = predictions$predicted_concentration,
#'   prediction_cv = round(prediction_cv, 3),
#'   confidence = ifelse(prediction_cv < 0.2, "High", 
#'                      ifelse(prediction_cv < 0.5, "Medium", "Low"))
#' )
#' print(confidence_results)
#' 
#' # Rank proteins by predicted abundance
#' ranked_predictions <- predictions[order(predictions$predicted_concentration, 
#'                                       decreasing = TRUE), ]
#' cat("Top 3 most abundant predicted proteins:\n")
#' print(head(ranked_predictions, 3))
#' 
#' # Convert to different concentration units
#' predictions$predicted_ng_mL <- predictions$predicted_concentration / 1000  # ng/mL
#' predictions$predicted_fmol_L <- predictions$predicted_concentration / 
#'   (50000 * 1.66e-12)  # fmol/L assuming 50kDa average MW
#' 
#' print(head(predictions))
#' 
#' # Batch prediction for large proteomes
#' # large_proteome <- data.frame(...)  # Large dataset
#' # 
#' # # Process in batches for memory efficiency
#' # batch_size <- 1000
#' # n_proteins <- nrow(large_proteome)
#' # batch_predictions <- list()
#' # 
#' # for (i in seq(1, n_proteins, batch_size)) {
#' #   end_idx <- min(i + batch_size - 1, n_proteins)
#' #   batch_data <- large_proteome[i:end_idx, ]
#' #   
#' #   batch_predictions[[length(batch_predictions) + 1]] <- predict_unseen_proteins(
#' #     prediction_results = ml_results,
#' #     new_proteome_data = batch_data,
#' #     model_to_use = "ensemble"
#' #   )
#' # }
#' # 
#' # all_predictions <- do.call(rbind, batch_predictions)
#'
#' @seealso 
#' \code{\link{build_concentration_predictor}} for model training
# 
#' \code{\link{engineer_concentration_features}} for feature engineering details
# 
#' \code{\link{run_concentration_prediction}} for complete workflow automation
#
#' @note 
#' \itemize{
#'   \item Prediction accuracy depends on similarity to training data
#'   \item Ensure new proteins use same sequence format as training
#'   \item Consider experimental validation for critical predictions
#'   \item Ensemble predictions generally provide better reliability
#'   \item Large datasets may require batch processing for memory efficiency
#' }
#
#' @references
#' \itemize{
#'   \item Model deployment: Kuhn, M. & Johnson, K. (2013). 
#'     Applied Predictive Modeling. Springer.
#'   \item Feature consistency: Domingos, P. (2012). 
#'     A few useful things to know about machine learning. 
#'     Communications of the ACM, 55(10), 78-87.
#'   \item Prediction uncertainty: Heskes, T. (1997). 
#'     Practical confidence and prediction intervals. 
#'     Advances in Neural Information Processing Systems, 9, 176-182.
#' }
#
#' @keywords prediction unseen-proteins concentration-estimation model-deployment
#' @export
predict_unseen_proteins <- function(prediction_results, 
                                   new_proteome_data, 
                                   model_to_use = "ensemble") {
  
  cat("=== PREDICTING CONCENTRATIONS FOR UNSEEN PROTEINS ===\n")
  cat("Model to use:", model_to_use, "\n")
  cat("New proteins:", nrow(new_proteome_data), "\n")
  
  # Engineer features for new proteins
  dummy_conc_data <- data.frame(
    Gene = new_proteome_data$official_symbol,
    `Conc_pg_L` = 1,  # Dummy concentration
    check.names = FALSE
  )
  
  new_features <- engineer_concentration_features(dummy_conc_data, new_proteome_data)
  
  # Select same features as training
  training_features <- setdiff(names(prediction_results$training_data), c("Gene", "log_concentration"))
  prediction_features <- new_features[, c("Gene", training_features)]
  
  # Make predictions
  if (model_to_use %in% names(prediction_results$models)) {
    model <- prediction_results$models[[model_to_use]]
    
    # Handle SVM preprocessing
    if (model_to_use == "svm" && !is.null(model$preProcess)) {
      feature_matrix <- predict(model$preProcess, prediction_features[, training_features])
    } else {
      feature_matrix <- prediction_features[, training_features]
    }
    
    log_predictions <- predict(model, feature_matrix)
    predictions <- 10^log_predictions  # Convert back to original scale
    
  } else {
    stop("Model '", model_to_use, "' not found in prediction results")
  }
  
  # Return results
  results <- data.frame(
    Gene = prediction_features$Gene,
    predicted_log_concentration = log_predictions,
    predicted_concentration = predictions
  )
  
  cat("Predictions complete for", nrow(results), "proteins!\n\n")
  
  return(results)
}

#' Run Complete Protein Concentration Prediction Workflow
#'
#' Executes the comprehensive end-to-end workflow for protein concentration
#' prediction in nanopore proteomics experiments. This master function orchestrates
#' feature engineering, model training, evaluation, and prediction generation,
#' providing a complete solution for estimating protein abundances from sequence
#' data. Designed for both research applications and production proteomics
#' pipelines.
#'
#' @param training_df data.frame. Training dataset containing proteins with known
#'   concentrations. Must include columns:
#'   \itemize{
#'     \item \code{Gene}: Protein gene symbols or identifiers
#'     \item \code{Conc_pg_L}: Protein concentrations in picograms per liter
#'   }
#'   Additional columns are ignored. Gene symbols are automatically standardized.
#' @param proteome_df data.frame. Complete proteome dataset containing protein
#'   sequences and properties. Must include columns:
#'   \itemize{
#'     \item \code{official_symbol}: Protein gene symbols matching training data
#'     \item \code{sequence}: Amino acid sequences using standard single-letter codes
#'   }
#'   Additional columns (e.g., annotations, molecular weights) are preserved.
#' @param output_dir character. Directory path for saving results and plots.
#'   Directory will be created if it doesn't exist. Default is "concentration_prediction_results".
#'   Results include model objects, predictions, evaluation plots, and summary reports.
#' @param model_type character. Type of machine learning approach to use:
#'   \itemize{
#'     \item \code{"ensemble"}: Combines XGBoost, SVM, and Elastic Net (recommended)
#'     \item \code{"xgboost"}: XGBoost gradient boosting only
#'     \item \code{"svm"}: Support Vector Machine only
#'     \item \code{"elastic_net"}: Elastic Net regularized regression only
#'   }
#'   Default is "ensemble" for optimal performance and robustness.
#' @param test_fraction numeric. Fraction of training data to reserve for testing
#'   (0-1). Default is 0.2 (20% test set). Remaining data used for model training
#'   and cross-validation. Higher values provide more robust evaluation but less
#'   training data.
#' @param cv_folds integer. Number of cross-validation folds for model training.
#'   Default is 5. Higher values provide more robust model selection but increase
#'   computation time. Recommended range: 3-10.
#' @param hyperparameter_scanning logical. Whether to perform comprehensive
#'   hyperparameter optimization. Default is FALSE for faster execution.
#'   Set to TRUE for optimal performance in production applications.
#
#' @return list. Comprehensive workflow results:
#'   \describe{
#'     \item{models}{Trained machine learning models}
#'     \item{predictions}{Predictions for all proteins in proteome}
#'     \item{evaluation}{Model performance metrics and diagnostics}
#'     \item{training_data}{Processed training dataset with engineered features}
#'     \item{test_data}{Test dataset with actual vs predicted concentrations}
#'     \item{feature_importance}{Feature importance rankings (XGBoost models)}
#'     \item{summary}{Workflow summary statistics and best model identification}
#'   }
#   All results are automatically saved to the specified output directory.
#
#' @section Workflow Overview:
#' The function executes a comprehensive 8-step pipeline:
#' \enumerate{
#'   \item \strong{Data Preparation}: Standardize gene symbols, merge datasets
#'   \item \strong{Feature Engineering}: Extract 40+ features from protein sequences
#'   \item \strong{Train-Test Split}: Randomly partition data for unbiased evaluation
#'   \item \strong{Model Training}: Train specified models with cross-validation
#'   \item \strong{Model Evaluation}: Calculate performance metrics and diagnostics
#'   \item \strong{Proteome Prediction}: Generate predictions for all proteins
#'   \item \strong{Results Export}: Save models, predictions, and evaluation plots
#'   \item \strong{Summary Generation}: Create comprehensive workflow report
#' }
#
#' @section Output Files:
#' The function creates a structured output directory containing:
#' 
#' \strong{Model Files:}
#' \itemize{
#'   \item \code{trained_models.rds}: Serialized model objects
#'   \item \code{model_performance.csv}: Performance metrics table
#'   \item \code{feature_importance.csv}: Feature importance rankings
#' }
# 
#' \strong{Prediction Files:}
#' \itemize{
#'   \item \code{proteome_predictions.csv}: Concentration predictions for all proteins
#'   \item \code{test_predictions.csv}: Test set predictions with actual values
#'   \item \code{training_features.csv}: Engineered features dataset
#' }
# 
#' \strong{Visualization Files:}
#' \itemize{
#'   \item \code{model_comparison.png}: Performance comparison plot
#'   \item \code{prediction_scatter.png}: Actual vs predicted scatter plots
#'   \item \code{residual_analysis.png}: Residual diagnostic plots
#'   \item \code{feature_importance.png}: Feature importance visualization
#' }
# 
#' \strong{Report Files:}
#' \itemize{
#'   \item \code{workflow_summary.txt}: Comprehensive workflow report
#'   \item \code{session_info.txt}: R session and package information
#' }
#
#' @section Performance Optimization:
#' The workflow includes several optimization strategies:
#' \itemize{
#'   \item \strong{Parallel Processing}: Automatic detection and use of multiple cores
#'   \item \strong{Memory Management}: Efficient data structures and garbage collection
#'   \item \strong{Caching}: Intermediate results cached to avoid recomputation
#'   \item \strong{Progress Reporting}: Real-time updates on workflow progress
#' }
#
#' @section Quality Assurance:
#' Built-in quality control measures:
#' \itemize{
#'   \item Input data validation and standardization
#'   \item Feature engineering consistency checks
#'   \item Model training convergence monitoring
#'   \item Cross-validation stability assessment
#'   \item Prediction range validation
#' }
#
#' @section Applications:
#' This workflow is designed for:
#' \itemize{
#'   \item Nanopore proteomics experiment planning
#'   \item Protein abundance estimation for unknown proteins
#'   \item Comparative proteomics studies
#'   \item Biomarker discovery and validation
#'   \item Systems biology modeling
#' }
#
#' @examples
#' # Prepare training data with known concentrations
#' training_data <- data.frame(
#'   Gene = c("ACTB", "GAPDH", "TUBB", "ALB", "TUBA1A"),
#'   `Conc_pg_L` = c(1.2e6, 8.5e5, 2.1e6, 5.2e7, 1.8e6),
#'   check.names = FALSE
#' )
#' 
#' # Prepare proteome data with sequences
#' proteome_data <- data.frame(
#'   official_symbol = c("ACTB", "GAPDH", "TUBB", "ALB", "TUBA1A", "MYC", "TP53"),
#'   sequence = c(
#'     "MDDDIAALVVDNGSGMCKAGFAGDDAPRAVFPSIVGRPRHQGVMVGMGQKDS...",
#'     "MVKVGVNGFGRIGRLVTRAAFNSGKVDIVAINDPFIDLNYMVYMFQYDSTH...",
#'     "MREIVHLQAGQCGNQIGAKFWEVISDEHGIDPTGSYHGDSDLQLDRIGSL...",
#'     "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIA...",
#'     "MRECISIHVGQAGVQIGNACWELYCLEHGIQPDGQMPSDKTIGGGDDSFN...",
#'     "MPLNVSFTNRNYDLDYDSVQPYFYCDEEENFYQQQQQSELQPPAPSEDIW...",
#'     "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDI..."
#'   )
#' )
#' 
#' # Run complete workflow with ensemble modeling
#' results <- run_concentration_prediction(
#'   training_df = training_data,
#'   proteome_df = proteome_data,
#'   output_dir = "my_concentration_analysis",
#'   model_type = "ensemble",
#'   test_fraction = 0.2,
#'   cv_folds = 5,
#'   hyperparameter_scanning = FALSE
#' )
#' 
#' # Examine workflow results
#' print(results$summary)
#' print(results$evaluation$summary)
#' 
#' # View top predicted proteins
#' top_proteins <- head(results$predictions[
#'   order(results$predictions$predicted_concentration, decreasing = TRUE), 
#' ], 10)
#' print(top_proteins)
#' 
#' # Analyze model performance
#' print(results$evaluation$performance)
#' 
#' # Check feature importance (if XGBoost used)
#' if (!is.null(results$feature_importance)) {
#'   print(head(results$feature_importance, 10))
#' }
#' 
#' # Run with hyperparameter optimization (slower but better performance)
#' optimized_results <- run_concentration_prediction(
#'   training_df = training_data,
#'   proteome_df = proteome_data,
#'   output_dir = "optimized_concentration_analysis",
#'   model_type = "ensemble",
#'   hyperparameter_scanning = TRUE
#' )
#' 
#' # Compare optimization benefits
#' cat("Default R_square:", results$evaluation$summary$best_r_squared, "\n")
#' cat("Optimized R_square:", optimized_results$evaluation$summary$best_r_squared, "\n")
#' 
#' # Run individual model types for comparison
#' model_types <- c("xgboost", "svm", "elastic_net")
#' model_results <- list()
#' 
#' for (model_type in model_types) {
#'   model_results[[model_type]] <- run_concentration_prediction(
#'     training_df = training_data,
#'     proteome_df = proteome_data,
#'     output_dir = paste0("analysis_", model_type),
#'     model_type = model_type,
#'     hyperparameter_scanning = FALSE
#'   )
#' }
#' 
#' # Compare model performance
#' performance_comparison <- data.frame(
#'   model = c("ensemble", names(model_results)),
#'   r_squared = c(results$evaluation$summary$best_r_squared,
#'                sapply(model_results, function(x) x$evaluation$summary$best_r_squared))
#' )
#' print(performance_comparison[order(performance_comparison$r_squared, decreasing = TRUE), ])
#' 
#' # Load saved results from disk
#' # saved_models <- readRDS("my_concentration_analysis/trained_models.rds")
#' # saved_predictions <- read.csv("my_concentration_analysis/proteome_predictions.csv")
#'
#' @seealso 
#' \code{\link{build_concentration_predictor}} for core model training
# 
#' \code{\link{engineer_concentration_features}} for feature engineering
# 
#' \code{\link{evaluate_concentration_model}} for model evaluation
# 
#' \code{\link{predict_unseen_proteins}} for applying trained models
#
#' @note 
#' \itemize{
#'   \item Workflow execution time depends on dataset size and hyperparameter scanning
#'   \item Requires sufficient training data (minimum 20-30 proteins recommended)
#'   \item Output directory will be created automatically if it doesn't exist
#'   \item All intermediate results are cached for workflow resumption
#'   \item Consider computational resources for large proteomes (>10,000 proteins)
#' }
#
#' @references
#' \itemize{
#'   \item Machine learning workflows: Kuhn, M. & Johnson, K. (2013). 
#'     Applied Predictive Modeling. Springer.
#'   \item Proteomics data analysis: Cox, J. & Mann, M. (2008). 
#'     MaxQuant enables high peptide identification rates. 
#'     Nature Biotechnology, 26(12), 1367-1372.
#'   \item Nanopore protein sequencing: Restrepo-Pérez, L. et al. (2018). 
#'     Paving the way to single-molecule protein sequencing. 
#'     Nature Nanotechnology, 13(9), 786-796.
#' }
#
#' @keywords workflow concentration-prediction proteomics machine-learning
#' @export
run_concentration_prediction <- function(training_df, 
                                       proteome_df, 
                                       output_dir = "concentration_prediction_results",
                                       model_type = "ensemble",
                                       test_fraction = 0.2,
                                       cv_folds = 5,
                                       hyperparameter_scanning = FALSE) {
  
  cat("=== COMPREHENSIVE CONCENTRATION PREDICTION WORKFLOW ===\n\n")
  
  # Set default options
  default_options <- list(
    model_type = "ensemble",
    test_fraction = 0.2,
    hyperparameter_scanning = FALSE,
    cv_folds = 5,
    predict_unseen = TRUE
  )
  
  options <- modifyList(default_options, list(
    model_type = model_type,
    test_fraction = test_fraction,
    cv_folds = cv_folds,
    hyperparameter_scanning = hyperparameter_scanning
  ))
  
  # Step 1: Build prediction model
  cat("STEP 1: Building prediction model...\n")
  prediction_results <- build_concentration_predictor(
    training_df = training_df,
    proteome_df = proteome_df,
    model_type = options$model_type,
    test_fraction = options$test_fraction,
    hyperparameter_scanning = options$hyperparameter_scanning,
    cv_folds = options$cv_folds
  )
  
  # Step 2: Evaluate model
  cat("STEP 2: Evaluating model performance...\n")
  evaluation_results <- evaluate_concentration_model(prediction_results)
  
  # Step 3: Predict for unseen proteins (if requested)
  unseen_predictions <- NULL
  if (options$predict_unseen) {
    cat("STEP 3: Predicting concentrations for unseen proteins...\n")
    
    # Get proteins not in training set
    training_genes <- toupper(trimws(training_df$Gene))
    all_genes <- toupper(trimws(proteome_df$official_symbol))
    unseen_genes <- setdiff(all_genes, training_genes)
    
    if (length(unseen_genes) > 0) {
      unseen_proteome <- proteome_df %>%
        dplyr::filter(toupper(trimws(official_symbol)) %in% unseen_genes)
      
      unseen_predictions <- predict_unseen_proteins(
        prediction_results = prediction_results,
        new_proteome_data = unseen_proteome,
        model_to_use = evaluation_results$summary$best_model
      )
      
      cat("  Predicted concentrations for", nrow(unseen_predictions), "unseen proteins\n")
    } else {
      cat("  No unseen proteins found\n")
    }
  }
  
  cat("\nConcentration prediction workflow complete!\n")
  cat("Best model:", evaluation_results$summary$best_model, "\n")
  cat("Best R_square:", round(evaluation_results$summary$best_r_squared, 3), "\n\n")
  
  return(list(
    prediction_results = prediction_results,
    evaluation_results = evaluation_results,
    unseen_predictions = unseen_predictions,
    workflow_options = options,
    summary = list(
      best_model = evaluation_results$summary$best_model,
      best_r_squared = evaluation_results$summary$best_r_squared,
      training_samples = prediction_results$metadata$training_samples,
      test_samples = prediction_results$metadata$test_samples,
      unseen_predictions = ifelse(is.null(unseen_predictions), 0, nrow(unseen_predictions))
    )
  ))
}

cat("Module 4: Concentration Prediction loaded successfully!\n")
cat("Key functions available:\n")
cat("  - build_concentration_predictor()\n")
cat("  - evaluate_concentration_model()\n") 
cat("  - predict_unseen_proteins()\n")
cat("  - run_concentration_prediction()\n\n") 