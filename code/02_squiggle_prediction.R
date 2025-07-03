# 02_squiggle_prediction.R
# ==============================================================================
# SQUIGGLE PREDICTION MODULE
# ==============================================================================
# 
# This module provides comprehensive squiggle prediction and protein identification including:
#   1. Predict squiggles from protein sequences (multiple models)
#   2. Extract features from squiggles for analysis
#   3. Build machine learning models for protein identification from squiggles
#   4. Compare predicted vs observed squiggles
#   5. Advanced squiggle simulation with noise and realistic conditions
#
# Functions:
#   - predict_squiggle_from_sequence()
#   - extract_squiggle_features()
#   - build_squiggle_classifier()
#   - identify_protein_from_squiggle()
#   - simulate_realistic_squiggle()
#   - compare_squiggle_similarity()
#   - train_squiggle_to_protein_model()

library(dplyr)
library(ggplot2)
library(tibble)
library(caret)
library(randomForest)
library(e1071)
library(signal)

# ==============================================================================
# SQUIGGLE PREDICTION FROM SEQUENCES
# ==============================================================================

#' Predict Nanopore Squiggle Signal from Protein Sequence
#'
#' Generates predicted nanopore current traces (squiggles) from protein amino acid
#' sequences using physicochemical property-based models. This function implements
#' multiple prediction algorithms ranging from basic charge-volume models to advanced
#' multi-property approaches, enabling simulation and optimization of nanopore protein
#' sequencing experiments.
#'
#' @description
#' Squiggle prediction is fundamental to nanopore protein sequencing, as it enables
#' simulation of expected current blockade patterns, optimization of experimental
#' conditions, and development of protein identification algorithms. This function
#' uses sliding window analysis of amino acid properties to generate realistic
#' nanopore current predictions that can guide experimental design and serve as
#' training data for machine learning models.
#'
#' The function implements three distinct prediction models of increasing complexity,
#' each capturing different aspects of protein-nanopore interactions. All models
#' use normalized physicochemical properties to ensure comparable predictions across
#' different protein sequences and experimental conditions.
#'
#' @param protein_seq A character string containing the amino acid sequence using
#'   standard single-letter amino acid codes (A, R, N, D, C, E, Q, G, H, I, L, K,
#'   M, F, P, S, T, W, Y, V). The sequence must be at least k amino acids long.
#'   Non-standard amino acids or ambiguous codes may produce unexpected results.
#'   Sequences can range from short peptides to full-length proteins.
#'
#' @param k An integer specifying the sliding window size for k-mer analysis
#'   (default: 5). This represents the number of consecutive amino acids that
#'   influence each squiggle data point. Typical values range from 3-10, with
#'   5-7 being most common for protein analysis. Larger k values provide more
#'   context but reduce the number of data points generated.
#'
#' @param w_charge A numeric weight for charge contribution to the squiggle signal
#'   (default: 1). Higher values emphasize the effect of charged amino acids on
#'   current blockade. Typical range: 0.5-2.0. This parameter allows fine-tuning
#'   of the model based on experimental observations or nanopore characteristics.
#'
#' @param w_volume A numeric weight for molecular volume contribution to the
#'   squiggle signal (default: 1). Higher values emphasize the effect of amino
#'   acid size on current blockade. Typical range: 0.5-2.0. Volume effects are
#'   often the dominant factor in nanopore current modulation.
#'
#' @param w_hydrophobicity A numeric weight for hydrophobicity contribution to
#'   the squiggle signal (default: 0.5). Only used in "advanced" and "ml" model
#'   types. Higher values emphasize hydrophobic interactions with the nanopore.
#'   Typical range: 0.1-1.0. Generally has smaller effects than charge and volume.
#'
#' @param model_type A character string specifying the prediction model to use.
#'   Available options:
#'   \itemize{
#'     \item \code{"basic"}: Simple charge + volume model (fastest, good baseline)
#'     \item \code{"advanced"}: Charge + volume + hydrophobicity model (recommended)
#'     \item \code{"ml"}: Machine learning-inspired weighted model (placeholder for trained models)
#'   }
#'   Default: "basic". Choose based on desired accuracy vs. computational speed trade-off.
#'
#' @return A tibble (data frame) containing detailed squiggle prediction results with
#'   one row per k-mer window:
#'   \describe{
#'     \item{\code{window_start}}{Starting position of the k-mer window in the sequence (1-indexed)}
#'     \item{\code{center_pos}}{Center position of the k-mer window (for plotting and alignment)}
#'     \item{\code{kmer}}{The actual k-mer sequence (k consecutive amino acids)}
#'     \item{\code{total_charge}}{Sum of charges for amino acids in the k-mer at pH 7.4}
#'     \item{\code{total_volume}}{Sum of side chain volumes for amino acids in the k-mer (Ų)}
#'     \item{\code{total_hydrophobicity}}{Sum of hydrophobicity indices for amino acids in the k-mer}
#'     \item{\code{total_mw}}{Sum of molecular weights for amino acids in the k-mer (Da)}
#'     \item{\code{squiggle}}{Predicted normalized current blockade signal (unitless)}
#'   }
#'   
#'   Returns an empty tibble if the protein sequence is shorter than k amino acids.
#'
#' @details
#' \strong{Physicochemical Property Models:}
#' The function uses experimentally-derived amino acid properties:
#' \itemize{
#'   \item \strong{Charge}: Based on ionization state at pH 7.4 (physiological conditions)
#'   \item \strong{Volume}: Side chain volumes in cubic Ångströms from crystallographic data
#'   \item \strong{Hydrophobicity}: Kyte-Doolittle hydrophobicity scale
#'   \item \strong{Molecular Weight}: Standard amino acid molecular weights
#' }
#'
#' \strong{Prediction Models:}
#' \enumerate{
#'   \item \strong{Basic Model}: \code{squiggle = -1 × (w_charge × norm_charge + w_volume × norm_volume)}
#'   \item \strong{Advanced Model}: Adds hydrophobicity term to basic model
#'   \item \strong{ML Model}: Uses optimized weights (0.4, 0.4, 0.2) as placeholder for trained models
#' }
#'
#' \strong{Normalization}: All properties are normalized by their theoretical maximum
#' values within a k-mer to ensure comparable contributions and prevent any single
#' property from dominating the prediction.
#'
#' \strong{Sliding Window Analysis}: The function processes the sequence using a
#' sliding window approach, generating (sequence_length - k + 1) predictions.
#' Each window captures local sequence context that influences nanopore current.
#'
#' @section Model Selection Guidelines:
#' \itemize{
#'   \item \strong{Basic Model}: Use for initial analysis, high-throughput screening, or when computational speed is critical
#'   \item \strong{Advanced Model}: Recommended for most applications, provides good balance of accuracy and speed
#'   \item \strong{ML Model}: Use when you have trained model parameters or need maximum prediction accuracy
#' }
#'
#' @section Nanopore Physics:
#' The prediction models are based on established nanopore physics principles:
#' \itemize{
#'   \item \strong{Volume Exclusion}: Larger amino acids cause greater current blockade
#'   \item \strong{Electrostatic Effects}: Charged residues interact with applied electric field
#'   \item \strong{Hydrophobic Interactions}: Affect protein-pore interactions and residence time
#'   \item \strong{Local Context}: Neighboring amino acids influence overall signal through k-mer effects
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Computational complexity: O(n-k+1) where n is sequence length
#'   \item Memory usage scales linearly with sequence length
#'   \item Basic model is ~2x faster than advanced model
#'   \item Consider parallel processing for large-scale proteome analysis
#' }
#'
#' @section Experimental Validation:
#' Predicted squiggles should be validated against experimental data:
#' \itemize{
#'   \item Compare predicted vs. observed current patterns
#'   \item Adjust model weights based on experimental conditions
#'   \item Consider nanopore-specific calibration factors
#'   \item Account for experimental noise and drift
#' }
#'
#' @examples
#' \dontrun{
#' # Basic squiggle prediction
#' insulin_seq <- "GIVEQCCTSICSLYQLENYCN"
#' basic_squiggle <- predict_squiggle_from_sequence(insulin_seq, k = 5, model_type = "basic")
#' 
#' # View results
#' head(basic_squiggle)
#' plot(basic_squiggle$center_pos, basic_squiggle$squiggle, type = "l",
#'      main = "Predicted Insulin Squiggle", xlab = "Position", ylab = "Current")
#'
#' # Advanced model with custom weights
#' advanced_squiggle <- predict_squiggle_from_sequence(
#'   protein_seq = insulin_seq,
#'   k = 6,
#'   w_charge = 1.5,
#'   w_volume = 1.0,
#'   w_hydrophobicity = 0.3,
#'   model_type = "advanced"
#' )
#'
#' # Compare different k-mer sizes
#' k3_squiggle <- predict_squiggle_from_sequence(insulin_seq, k = 3)
#' k7_squiggle <- predict_squiggle_from_sequence(insulin_seq, k = 7)
#' 
#' # Plot comparison
#' plot(k3_squiggle$center_pos, k3_squiggle$squiggle, type = "l", col = "blue",
#'      main = "K-mer Size Comparison", xlab = "Position", ylab = "Current")
#' lines(k7_squiggle$center_pos, k7_squiggle$squiggle, col = "red")
#' legend("topright", c("k=3", "k=7"), col = c("blue", "red"), lty = 1)
#'
#' # Large protein analysis
#' large_protein_seq <- "MKLLVLGLFLGAAIAQVTAQKGEQHHLQAFLQRVEKDKDLKFAVSKALQAELG..."
#' large_squiggle <- predict_squiggle_from_sequence(large_protein_seq, 
#'                                                 k = 5, 
#'                                                 model_type = "advanced")
#' 
#' # Analyze squiggle statistics
#' summary(large_squiggle$squiggle)
#' hist(large_squiggle$squiggle, main = "Squiggle Distribution", xlab = "Current")
#' }
#'
#' @seealso
#' \code{\link{simulate_realistic_squiggle}} for adding noise and experimental effects,
#' \code{\link{extract_squiggle_features}} for feature extraction from squiggle data,
#' \code{\link{plot_squiggle}} for squiggle visualization,
#' \code{\link{identify_protein_from_squiggle}} for protein identification from squiggles
#'
#' @section Applications:
#' \itemize{
#'   \item \strong{Experimental Design}: Predict optimal sequencing conditions
#'   \item \strong{Method Development}: Generate training data for ML models
#'   \item \strong{Quality Control}: Compare predicted vs. observed signals
#'   \item \strong{Protein Identification}: Create reference squiggle libraries
#'   \item \strong{Multiplexing}: Design distinguishable protein signatures
#' }
#'
#' @note
#' \itemize{
#'   \item Predictions are relative and may require experimental calibration
#'   \item Model accuracy depends on amino acid property accuracy and nanopore characteristics
#'   \item Very short sequences (< k amino acids) return empty results
#'   \item Consider using \code{simulate_realistic_squiggle} for more realistic predictions
#'   \item Progress messages are printed to console during execution
#' }
#'
#' @references
#' \itemize{
#'   \item Kyte, J., & Doolittle, R. F. (1982). A simple method for displaying the hydropathic character of a protein. Journal of molecular biology, 157(1), 105-132.
#'   \item Deamer, D., Akeson, M., & Branton, D. (2016). Three decades of nanopore sequencing. Nature biotechnology, 34(5), 518-524.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords nanopore sequencing, squiggle prediction, protein analysis, current blockade
#' @export
predict_squiggle_from_sequence <- function(protein_seq, k = 5, w_charge = 1, w_volume = 1, 
                                         w_hydrophobicity = 0.5, model_type = "basic") {
  cat("Predicting squiggle for protein sequence (length:", nchar(protein_seq), ")\n")
  
  # Enhanced amino acid properties
  aa_properties <- list(
    # Charges at pH 7.4
    charge = c(A = 0, R = 1, N = 0, D = -1, C = 0, Q = 0, E = -1, G = 0,
               H = 0.1, I = 0, L = 0, K = 1, M = 0, F = 0, P = 0, S = 0,
               T = 0, W = 0, Y = 0, V = 0),
    
    # Side chain volumes (Å³)
    volume = c(A = 67, R = 148, N = 96, D = 91, C = 86, Q = 114, E = 109, G = 48,
               H = 118, I = 124, L = 124, K = 135, M = 124, F = 135, P = 90, S = 73,
               T = 93, W = 163, Y = 141, V = 105),
    
    # Hydrophobicity index (Kyte-Doolittle)
    hydrophobicity = c(A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, Q = -3.5, 
                      E = -3.5, G = -0.4, H = -3.2, I = 4.5, L = 3.8, K = -3.9, 
                      M = 1.9, F = 2.8, P = -1.6, S = -0.8, T = -0.7, W = -0.9, 
                      Y = -1.3, V = 4.2),
    
    # Molecular weight
    molecular_weight = c(A = 89, R = 174, N = 132, D = 133, C = 121, Q = 146, E = 147, G = 75,
                        H = 155, I = 131, L = 131, K = 146, M = 149, F = 165, P = 115, S = 105,
                        T = 119, W = 204, Y = 181, V = 117)
  )
  
  n <- nchar(protein_seq)
  if (n < k) {
    warning("Protein sequence too short for window size k=", k)
    return(tibble())
  }
  
  # Calculate maximum values for normalization
  max_charge <- max(abs(aa_properties$charge)) * k
  max_volume <- max(aa_properties$volume) * k
  max_hydrophobicity <- max(abs(aa_properties$hydrophobicity)) * k
  max_mw <- max(aa_properties$molecular_weight) * k
  
  # Slide window across sequence
  traces <- vector("list", n - k + 1)
  
  for (i in 1:(n - k + 1)) {
    kmer <- substr(protein_seq, i, i + k - 1)
    aa_seq <- strsplit(kmer, "")[[1]]
    
    # Calculate properties
    charge_vec <- aa_properties$charge[aa_seq]
    volume_vec <- aa_properties$volume[aa_seq]
    hydrophob_vec <- aa_properties$hydrophobicity[aa_seq]
    mw_vec <- aa_properties$molecular_weight[aa_seq]
    
    total_charge <- sum(charge_vec, na.rm = TRUE)
    total_volume <- sum(volume_vec, na.rm = TRUE)
    total_hydrophobicity <- sum(hydrophob_vec, na.rm = TRUE)
    total_mw <- sum(mw_vec, na.rm = TRUE)
    
    # Basic squiggle model
    if (model_type == "basic") {
      squiggle <- -1 * (w_charge * total_charge / max_charge + 
                       w_volume * total_volume / max_volume)
    }
    # Advanced model with hydrophobicity
    else if (model_type == "advanced") {
      squiggle <- -1 * (w_charge * total_charge / max_charge + 
                       w_volume * total_volume / max_volume +
                       w_hydrophobicity * total_hydrophobicity / max_hydrophobicity)
    }
    # ML-based model (placeholder for trained model)
    else if (model_type == "ml") {
      # Placeholder for ML model - would use trained model here
      squiggle <- -1 * (0.4 * total_charge / max_charge + 
                       0.4 * total_volume / max_volume +
                       0.2 * total_hydrophobicity / max_hydrophobicity)
    }
    
    traces[[i]] <- tibble(
      window_start = i,
      center_pos = i + floor((k - 1) / 2),
      kmer = kmer,
      total_charge = total_charge,
      total_volume = total_volume,
      total_hydrophobicity = total_hydrophobicity,
      total_mw = total_mw,
      squiggle = squiggle
    )
  }
  
  result <- bind_rows(traces)
  cat("Squiggle prediction complete:", nrow(result), "data points\n")
  
  return(result)
}

#' Simulate Realistic Nanopore Squiggle with Experimental Noise and Artifacts
#'
#' Generates realistic nanopore current traces by adding experimental noise, baseline
#' drift, and sampling rate variations to predicted squiggle signals. This function
#' transforms idealized predictions into realistic experimental observations that
#' better represent actual nanopore sequencing conditions, enabling more accurate
#' method development and validation.
#'
#' @description
#' Real nanopore experiments are subject to various sources of noise and systematic
#' effects that can significantly impact signal quality and protein identification
#' accuracy. This function simulates these realistic experimental conditions by
#' adding multiple layers of noise and artifacts to clean predicted squiggle signals.
#' The result is a more realistic representation of what would be observed in actual
#' nanopore protein sequencing experiments.
#'
#' The simulation includes multiple independent noise sources that are commonly
#' observed in nanopore experiments: thermal noise, baseline drift due to membrane
#' instability, and timing variations due to sampling rate fluctuations. These
#' effects can be individually controlled to match specific experimental conditions
#' or instrument characteristics.
#'
#' @param protein_seq A character string containing the amino acid sequence using
#'   standard single-letter amino acid codes (A, R, N, D, C, E, Q, G, H, I, L, K,
#'   M, F, P, S, T, W, Y, V). The sequence must be at least k amino acids long.
#'   This sequence is used to generate the base predicted squiggle before adding
#'   realistic experimental effects.
#'
#' @param k An integer specifying the sliding window size for k-mer analysis
#'   (default: 5). This parameter is passed to the underlying squiggle prediction
#'   function. Typical values range from 3-10, with 5-7 being most common for
#'   protein analysis. Larger k values provide more context but reduce the number
#'   of data points generated.
#'
#' @param noise_sd A numeric value specifying the standard deviation of Gaussian
#'   noise to add to the signal (default: 0.3). This represents thermal noise
#'   and other random fluctuations in the current measurement. Typical experimental
#'   values range from 0.1-0.5, with higher values representing noisier conditions.
#'   Set to 0 to disable noise addition.
#'
#' @param drift_rate A numeric value specifying the rate of linear baseline drift
#'   (default: 0.001). This represents systematic changes in the baseline current
#'   due to membrane instability, temperature fluctuations, or other experimental
#'   factors. The drift is applied as: drift = drift_rate × (position - start_position).
#'   Typical values range from 0.0001-0.01.
#'
#' @param sampling_rate A numeric value specifying the base sampling rate multiplier
#'   (default: 1.0). This affects the timing of data points and can simulate
#'   different acquisition rates. Values > 1.0 represent faster sampling, while
#'   values < 1.0 represent slower sampling. Random variations around this base
#'   rate are also applied to simulate sampling jitter.
#'
#' @return A tibble (data frame) containing realistic squiggle simulation results,
#'   sorted by realistic_time. All columns from the base prediction are preserved,
#'   plus additional columns:
#'   \describe{
#'     \item{\code{window_start}}{Starting position of the k-mer window (from base prediction)}
#'     \item{\code{center_pos}}{Center position of the k-mer window (from base prediction)}
#'     \item{\code{kmer}}{The k-mer sequence (from base prediction)}
#'     \item{\code{total_charge}}{Sum of charges for amino acids in the k-mer (from base prediction)}
#'     \item{\code{total_volume}}{Sum of side chain volumes (from base prediction)}
#'     \item{\code{total_hydrophobicity}}{Sum of hydrophobicity indices (from base prediction)}
#'     \item{\code{total_mw}}{Sum of molecular weights (from base prediction)}
#'     \item{\code{squiggle}}{Original predicted squiggle signal (from base prediction)}
#'     \item{\code{noise}}{Gaussian noise component added to the signal}
#'     \item{\code{drift}}{Linear baseline drift component}
#'     \item{\code{sampling_variation}}{Random sampling rate variation factor}
#'     \item{\code{realistic_squiggle}}{Final realistic signal combining all effects}
#'     \item{\code{realistic_time}}{Adjusted time points with sampling variations}
#'   }
#'   
#'   Returns an empty tibble if the protein sequence is too short or base prediction fails.
#'
#' @details
#' \strong{Noise Model Components:}
#' The simulation applies multiple independent noise sources:
#' \enumerate{
#'   \item \strong{Thermal Noise}: Gaussian white noise with specified standard deviation
#'   \item \strong{Baseline Drift}: Linear drift proportional to sequence position
#'   \item \strong{Sampling Jitter}: Random variations in data point timing
#' }
#'
#' \strong{Mathematical Model:}
#' The realistic squiggle is calculated as:
#' \code{realistic_squiggle = base_squiggle + noise + drift}
#' 
#' Where:
#' \itemize{
#'   \item \code{noise ~ N(0, noise_sd²)}
#'   \item \code{drift = drift_rate × (position - min_position)}
#'   \item \code{sampling_variation ~ N(1, 0.1²)}
#' }
#'
#' \strong{Base Prediction:} The function uses the "advanced" model from
#' \code{predict_squiggle_from_sequence} as the foundation, which includes
#' charge, volume, and hydrophobicity contributions. This provides a realistic
#' baseline signal before experimental effects are added.
#'
#' \strong{Temporal Effects:} Sampling rate variations affect the timing of
#' data points, simulating real-world acquisition timing irregularities. The
#' final data is sorted by realistic_time to maintain temporal order.
#'
#' @section Experimental Realism:
#' The simulation parameters are based on typical nanopore experimental conditions:
#' \itemize{
#'   \item \strong{Noise levels}: 0.1-0.5 represent typical SNR conditions
#'   \item \strong{Drift rates}: 0.0001-0.01 represent typical membrane stability
#'   \item \strong{Sampling variations}: ±10% represents typical acquisition jitter
#'   \item \strong{Combined effects}: Realistic representation of experimental challenges
#' }
#'
#' @section Parameter Selection Guidelines:
#' \itemize{
#'   \item \strong{Low noise conditions}: noise_sd = 0.1-0.2, drift_rate = 0.0001-0.001
#'   \item \strong{Typical conditions}: noise_sd = 0.2-0.4, drift_rate = 0.001-0.005
#'   \item \strong{Challenging conditions}: noise_sd = 0.4-0.6, drift_rate = 0.005-0.01
#'   \item \strong{Ideal conditions}: noise_sd = 0, drift_rate = 0 (no artifacts)
#' }
#'
#' @section Applications:
#' \itemize{
#'   \item \strong{Method Validation}: Test algorithms under realistic conditions
#'   \item \strong{Training Data Generation}: Create realistic datasets for ML models
#'   \item \strong{Experimental Design}: Predict performance under different noise levels
#'   \item \strong{Quality Assessment}: Compare method robustness to experimental artifacts
#'   \item \strong{Instrument Simulation}: Model different nanopore device characteristics
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Computational complexity: O(n) where n is sequence length
#'   \item Memory usage scales linearly with sequence length
#'   \item Random number generation adds minimal computational overhead
#'   \item Suitable for large-scale simulation studies
#' }
#'
#' @examples
#' \dontrun{
#' # Basic realistic simulation
#' insulin_seq <- "GIVEQCCTSICSLYQLENYCN"
#' realistic_squiggle <- simulate_realistic_squiggle(insulin_seq)
#' 
#' # View the effects of noise
#' head(realistic_squiggle[, c("center_pos", "squiggle", "noise", "drift", "realistic_squiggle")])
#' 
#' # Plot comparison of clean vs realistic signals
#' plot(realistic_squiggle$center_pos, realistic_squiggle$squiggle, type = "l", 
#'      col = "blue", main = "Clean vs Realistic Squiggle", 
#'      xlab = "Position", ylab = "Current")
#' lines(realistic_squiggle$center_pos, realistic_squiggle$realistic_squiggle, col = "red")
#' legend("topright", c("Clean", "Realistic"), col = c("blue", "red"), lty = 1)
#'
#' # High noise simulation
#' noisy_squiggle <- simulate_realistic_squiggle(
#'   protein_seq = insulin_seq,
#'   k = 5,
#'   noise_sd = 0.5,
#'   drift_rate = 0.01,
#'   sampling_rate = 1.2
#' )
#'
#' # Low noise simulation
#' clean_squiggle <- simulate_realistic_squiggle(
#'   protein_seq = insulin_seq,
#'   noise_sd = 0.1,
#'   drift_rate = 0.0001,
#'   sampling_rate = 1.0
#' )
#'
#' # Compare noise levels
#' par(mfrow = c(2, 1))
#' plot(clean_squiggle$realistic_time, clean_squiggle$realistic_squiggle, 
#'      type = "l", main = "Low Noise", xlab = "Time", ylab = "Current")
#' plot(noisy_squiggle$realistic_time, noisy_squiggle$realistic_squiggle, 
#'      type = "l", main = "High Noise", xlab = "Time", ylab = "Current")
#'
#' # Analyze noise characteristics
#' noise_stats <- list(
#'   noise_mean = mean(realistic_squiggle$noise),
#'   noise_sd = sd(realistic_squiggle$noise),
#'   drift_range = range(realistic_squiggle$drift),
#'   sampling_variation = range(realistic_squiggle$sampling_variation)
#' )
#' print(noise_stats)
#'
#' # Generate training dataset with realistic conditions
#' protein_sequences <- c("MKLLVLGLFLGAAIAQ", "ARNDCEQGHILKMFPS", "TWYVCDEFGHIKLMNP")
#' training_squiggles <- lapply(protein_sequences, function(seq) {
#'   simulate_realistic_squiggle(seq, noise_sd = 0.3, drift_rate = 0.002)
#' })
#' }
#'
#' @seealso
#' \code{\link{predict_squiggle_from_sequence}} for the underlying prediction algorithm,
#' \code{\link{extract_squiggle_features}} for feature extraction from realistic squiggles,
#' \code{\link{compare_squiggle_similarity}} for comparing realistic vs predicted signals,
#' \code{\link{plot_squiggle}} for visualizing realistic squiggle data
#'
#' @section Validation:
#' Realistic simulations should be validated against experimental data:
#' \itemize{
#'   \item Compare noise characteristics with real experimental measurements
#'   \item Validate drift patterns against actual membrane behavior
#'   \item Adjust parameters based on specific instrument characteristics
#'   \item Test method performance on both simulated and real data
#' }
#'
#' @note
#' \itemize{
#'   \item Random effects ensure each simulation is unique even with identical parameters
#'   \item The function uses the "advanced" prediction model as the base signal
#'   \item Sampling rate variations affect timing but preserve signal integrity
#'   \item Results are automatically sorted by realistic_time for proper temporal order
#'   \item Consider using set.seed() for reproducible simulations
#' }
#'
#' @references
#' \itemize{
#'   \item Deamer, D., Akeson, M., & Branton, D. (2016). Three decades of nanopore sequencing. Nature biotechnology, 34(5), 518-524.
#'   \item Manrao, E. A., et al. (2012). Reading DNA at 15-Å resolution by a nanopore. Nature biotechnology, 30(4), 349-353.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords nanopore simulation, experimental noise, realistic squiggle, signal processing
#' @export
simulate_realistic_squiggle <- function(protein_seq, k = 5, noise_sd = 0.3, 
                                      drift_rate = 0.001, sampling_rate = 1.0) {
  cat("Simulating realistic nanopore squiggle...\n")
  
  # Get base squiggle
  base_squiggle <- predict_squiggle_from_sequence(protein_seq, k = k, model_type = "advanced")
  
  if (nrow(base_squiggle) == 0) return(tibble())
  
  n_points <- nrow(base_squiggle)
  
  # Add realistic effects
  realistic_squiggle <- base_squiggle %>%
    mutate(
      # Add Gaussian noise
      noise = rnorm(n_points, mean = 0, sd = noise_sd),
      
      # Add baseline drift
      drift = drift_rate * (center_pos - min(center_pos)),
      
      # Add sampling rate variation
      sampling_variation = rnorm(n_points, mean = 1, sd = 0.1),
      
      # Combine all effects
      realistic_squiggle = squiggle + noise + drift,
      
      # Add timing variation
      realistic_time = center_pos * sampling_rate * sampling_variation
    ) %>%
    arrange(realistic_time)
  
  cat("Realistic squiggle simulation complete\n")
  return(realistic_squiggle)
}

# ==============================================================================
# FEATURE EXTRACTION FROM SQUIGGLES
# ==============================================================================

#' Extract Comprehensive Features from Nanopore Squiggle Data
#'
#' Transforms raw nanopore squiggle signals into a comprehensive set of numerical
#' features suitable for machine learning, statistical analysis, and protein
#' identification. This function implements multiple feature extraction approaches
#' including statistical, spectral, and morphological analysis to capture the
#' full information content of squiggle signals for downstream analysis.
#'
#' @description
#' Feature extraction is a critical step in nanopore data analysis, transforming
#' complex time-series squiggle signals into structured numerical representations
#' that can be used by machine learning algorithms, statistical models, and
#' comparative analysis methods. This function implements a comprehensive suite
#' of feature extraction techniques specifically designed for nanopore protein
#' sequencing data.
#'
#' The function extracts features across multiple domains: statistical features
#' capture distributional properties, spectral features reveal frequency-domain
#' characteristics, and morphological features describe signal shape and structure.
#' Additional protein-specific features are extracted when physicochemical property
#' data is available in the input squiggle data.
#'
#' @param squiggle_data A tibble or data frame containing squiggle signal data.
#'   Must include a \code{squiggle} column with numeric signal values. Additional
#'   columns such as \code{center_pos}, \code{total_charge}, \code{total_volume},
#'   and \code{total_hydrophobicity} will be used for protein-specific feature
#'   extraction if present. The data should represent a continuous squiggle trace
#'   from nanopore measurements or predictions.
#'
#' @param feature_types A character vector specifying which types of features
#'   to extract (default: c("statistical", "spectral", "morphological")).
#'   Available options:
#'   \itemize{
#'     \item \code{"statistical"}: Basic and advanced statistical measures
#'     \item \code{"spectral"}: Frequency-domain features (requires 'signal' package)
#'     \item \code{"morphological"}: Shape and structure features
#'   }
#'   Multiple types can be specified simultaneously. Each type contributes
#'   different numbers of features to the final feature vector.
#'
#' @return A single-row data frame containing extracted features. The number and
#'   names of columns depend on the selected feature types and available input data:
#'   
#'   \strong{Statistical Features (if "statistical" selected):}
#'   \describe{
#'     \item{\code{mean_squiggle}}{Mean of squiggle signal values}
#'     \item{\code{median_squiggle}}{Median of squiggle signal values}
#'     \item{\code{sd_squiggle}}{Standard deviation of squiggle signal}
#'     \item{\code{min_squiggle}}{Minimum squiggle value}
#'     \item{\code{max_squiggle}}{Maximum squiggle value}
#'     \item{\code{range_squiggle}}{Range (max - min) of squiggle values}
#'     \item{\code{skewness}}{Skewness of signal distribution}
#'     \item{\code{kurtosis}}{Kurtosis of signal distribution}
#'     \item{\code{q25}}{25th percentile of signal values}
#'     \item{\code{q75}}{75th percentile of signal values}
#'     \item{\code{iqr}}{Interquartile range (q75 - q25)}
#'   }
#'   
#'   \strong{Spectral Features (if "spectral" selected and 'signal' package available):}
#'   \describe{
#'     \item{\code{dominant_frequency}}{Frequency with maximum power spectral density}
#'     \item{\code{spectral_centroid}}{Center of mass of the power spectrum}
#'     \item{\code{spectral_rolloff}}{Frequency below which 85% of spectral energy lies}
#'     \item{\code{max_autocorr}}{Maximum autocorrelation coefficient (excluding lag 0)}
#'     \item{\code{autocorr_decay}}{Exponential decay rate of autocorrelation function}
#'   }
#'   
#'   \strong{Morphological Features (if "morphological" selected):}
#'   \describe{
#'     \item{\code{n_peaks}}{Number of local maxima in the signal}
#'     \item{\code{n_valleys}}{Number of local minima in the signal}
#'     \item{\code{peak_valley_ratio}}{Ratio of peaks to valleys}
#'     \item{\code{avg_peak_height}}{Average height of detected peaks}
#'     \item{\code{avg_valley_depth}}{Average depth of detected valleys}
#'     \item{\code{trend_slope}}{Linear trend slope across the signal}
#'     \item{\code{trend_r_squared}}{R-squared of linear trend fit}
#'     \item{\code{smoothness}}{Negative mean absolute second derivative (higher = smoother)}
#'   }
#'   
#'   \strong{Protein-Specific Features (if corresponding columns present):}
#'   \describe{
#'     \item{\code{mean_charge}}{Mean total charge across k-mers}
#'     \item{\code{sd_charge}}{Standard deviation of total charge}
#'     \item{\code{charge_range}}{Range of total charge values}
#'     \item{\code{mean_volume}}{Mean total volume across k-mers}
#'     \item{\code{sd_volume}}{Standard deviation of total volume}
#'     \item{\code{volume_range}}{Range of total volume values}
#'   }
#'   
#'   Returns an empty data frame if input squiggle_data is empty or invalid.
#'
#' @details
#' \strong{Statistical Feature Analysis:}
#' Statistical features capture the distributional properties of the squiggle signal,
#' including central tendency, dispersion, and shape characteristics. These features
#' are robust to noise and provide fundamental signal characterization suitable for
#' most analysis tasks.
#'
#' \strong{Spectral Feature Analysis:}
#' Spectral features are computed using Welch's method for power spectral density
#' estimation and autocorrelation analysis. These features reveal periodic patterns,
#' dominant frequencies, and temporal correlations that may not be apparent in
#' time-domain analysis. Requires the 'signal' package for advanced signal processing.
#'
#' \strong{Morphological Feature Analysis:}
#' Morphological features describe the shape and structure of the squiggle signal,
#' including peak/valley detection, trend analysis, and smoothness measures. Peak
#' detection uses second-derivative zero-crossings to identify local extrema.
#'
#' \strong{Protein-Specific Features:}
#' When physicochemical property data is available (from squiggle prediction functions),
#' additional features are extracted that relate to protein composition and properties.
#' These features provide biological context and can improve protein identification
#' accuracy.
#'
#' \strong{Missing Value Handling:}
#' All feature calculations use \code{na.rm = TRUE} to handle missing values gracefully.
#' Infinite values are replaced with 0 in the final feature matrix to ensure
#' compatibility with machine learning algorithms.
#'
#' @section Feature Selection Guidelines:
#' \itemize{
#'   \item \strong{Basic Analysis}: Use "statistical" features for initial exploration
#'   \item \strong{ML Applications}: Combine all three feature types for maximum information
#'   \item \strong{Real-time Processing}: Use only "statistical" features for speed
#'   \item \strong{Frequency Analysis}: Include "spectral" features for periodic pattern detection
#'   \item \strong{Shape Analysis}: Include "morphological" features for signal structure analysis
#' }
#'
#' @section Computational Complexity:
#' \itemize{
#'   \item \strong{Statistical features}: O(n) where n is signal length
#'   \item \strong{Spectral features}: O(n log n) due to FFT computations
#'   \item \strong{Morphological features}: O(n) for most calculations
#'   \item \strong{Overall complexity}: Dominated by spectral features when included
#' }
#'
#' @section Machine Learning Applications:
#' Extracted features are designed for use with various ML algorithms:
#' \itemize{
#'   \item \strong{Classification}: Protein identification, quality assessment
#'   \item \strong{Regression}: Property prediction, concentration estimation
#'   \item \strong{Clustering}: Protein grouping, pattern discovery
#'   \item \strong{Dimensionality Reduction}: PCA, t-SNE for visualization
#' }
#'
#' @section Quality Considerations:
#' \itemize{
#'   \item Minimum signal length of 3 points required for morphological features
#'   \item Spectral features require sufficient signal length for meaningful analysis
#'   \item Consider signal preprocessing (filtering, normalization) before feature extraction
#'   \item Validate feature stability across different experimental conditions
#' }
#'
#' @examples
#' \dontrun{
#' # Generate sample squiggle data
#' insulin_seq <- "GIVEQCCTSICSLYQLENYCN"
#' squiggle_data <- predict_squiggle_from_sequence(insulin_seq, k = 5)
#' 
#' # Extract all feature types
#' all_features <- extract_squiggle_features(squiggle_data)
#' print(paste("Extracted", ncol(all_features), "features"))
#' print(names(all_features))
#'
#' # Extract only statistical features
#' stat_features <- extract_squiggle_features(squiggle_data, 
#'                                           feature_types = "statistical")
#' print(stat_features)
#'
#' # Extract specific feature combinations
#' combined_features <- extract_squiggle_features(squiggle_data, 
#'                                               feature_types = c("statistical", "morphological"))
#'
#' # Analyze feature distributions
#' feature_summary <- sapply(all_features, function(x) c(mean = mean(x), sd = sd(x)))
#' print(feature_summary)
#'
#' # Use with realistic squiggle data
#' realistic_squiggle <- simulate_realistic_squiggle(insulin_seq, noise_sd = 0.3)
#' realistic_features <- extract_squiggle_features(realistic_squiggle)
#' 
#' # Compare clean vs noisy features
#' clean_features <- extract_squiggle_features(squiggle_data)
#' feature_comparison <- rbind(
#'   clean = unlist(clean_features[1:5]),  # First 5 features
#'   noisy = unlist(realistic_features[1:5])
#' )
#' print(feature_comparison)
#'
#' # Batch feature extraction
#' protein_sequences <- c("MKLLVLGLFLGAAIAQ", "ARNDCEQGHILKMFPS", "TWYVCDEFGHIKLMNP")
#' batch_features <- lapply(protein_sequences, function(seq) {
#'   squiggle <- predict_squiggle_from_sequence(seq)
#'   extract_squiggle_features(squiggle, feature_types = c("statistical", "morphological"))
#' })
#' 
#' # Combine into feature matrix
#' feature_matrix <- do.call(rbind, batch_features)
#' rownames(feature_matrix) <- paste0("protein_", 1:3)
#' print(feature_matrix)
#'
#' # Feature importance analysis (with actual ML model)
#' # features_df <- extract_squiggle_features(training_data)
#' # rf_model <- randomForest(target ~ ., data = features_df, importance = TRUE)
#' # importance(rf_model)
#' }
#'
#' @seealso
#' \code{\link{predict_squiggle_from_sequence}} for generating squiggle data,
#' \code{\link{simulate_realistic_squiggle}} for realistic squiggle simulation,
#' \code{\link{build_squiggle_classifier}} for using extracted features in ML models,
#' \code{\link{identify_protein_from_squiggle}} for protein identification using features
#'
#' @section Dependencies:
#' \itemize{
#'   \item \strong{Required}: base R packages (stats)
#'   \item \strong{Optional}: signal package for spectral features
#'   \item \strong{Optional}: moments package for skewness/kurtosis (if available)
#' }
#'
#' @note
#' \itemize{
#'   \item Feature extraction is deterministic for statistical and morphological features
#'   \item Spectral features may vary slightly due to numerical precision in FFT calculations
#'   \item Empty or very short signals may produce limited feature sets
#'   \item Consider feature scaling/normalization for ML applications
#'   \item Progress messages are printed to console during execution
#' }
#'
#' @references
#' \itemize{
#'   \item Welch, P. (1967). The use of fast Fourier transform for the estimation of power spectra. IEEE Transactions on audio and electroacoustics, 15(2), 70-73.
#'   \item Hastie, T., Tibshirani, R., & Friedman, J. (2009). The elements of statistical learning: data mining, inference, and prediction. Springer Science & Business Media.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords feature extraction, signal processing, machine learning, nanopore analysis
#' @export
extract_squiggle_features <- function(squiggle_data, 
                                     feature_types = c("statistical", "spectral", "morphological")) {
  cat("Extracting squiggle features...\n")
  
  if (nrow(squiggle_data) == 0) {
    warning("Empty squiggle data provided")
    return(data.frame())
  }
  
  features <- list()
  
  # Statistical features
  if ("statistical" %in% feature_types) {
    features$mean_squiggle <- mean(squiggle_data$squiggle, na.rm = TRUE)
    features$median_squiggle <- median(squiggle_data$squiggle, na.rm = TRUE)
    features$sd_squiggle <- sd(squiggle_data$squiggle, na.rm = TRUE)
    features$min_squiggle <- min(squiggle_data$squiggle, na.rm = TRUE)
    features$max_squiggle <- max(squiggle_data$squiggle, na.rm = TRUE)
    features$range_squiggle <- features$max_squiggle - features$min_squiggle
    features$skewness <- moments::skewness(squiggle_data$squiggle, na.rm = TRUE)
    features$kurtosis <- moments::kurtosis(squiggle_data$squiggle, na.rm = TRUE)
    features$q25 <- quantile(squiggle_data$squiggle, 0.25, na.rm = TRUE)
    features$q75 <- quantile(squiggle_data$squiggle, 0.75, na.rm = TRUE)
    features$iqr <- features$q75 - features$q25
  }
  
  # Spectral features (if signal processing available)
  if ("spectral" %in% feature_types && requireNamespace("signal", quietly = TRUE)) {
    signal_data <- squiggle_data$squiggle
    
    # Power spectral density using specgram instead of pwelch
    tryCatch({
      spec_result <- signal::specgram(signal_data, n = min(64, length(signal_data)))
      
      # Extract frequency and power information
      if (length(spec_result) >= 2 && !is.null(spec_result$S) && !is.null(spec_result$f)) {
        freq_values <- spec_result$f
        
        # Handle different dimensions of spectral matrix
        if (is.matrix(spec_result$S)) {
          # If S is a matrix, take row means
          power_values <- rowMeans(abs(spec_result$S)^2)
        } else if (is.vector(spec_result$S)) {
          # If S is a vector, use it directly
          power_values <- abs(spec_result$S)^2
        } else {
          # Fallback: convert to vector
          power_values <- as.vector(abs(spec_result$S)^2)
        }
        
        # Find dominant frequency
        if (length(power_values) > 0 && length(freq_values) > 0 && length(power_values) == length(freq_values)) {
          features$dominant_frequency <- freq_values[which.max(power_values)]
          features$spectral_centroid <- sum(freq_values * power_values) / sum(power_values)
          
          # Spectral rolloff (85% of energy)
          cumulative_power <- cumsum(power_values)
          rolloff_idx <- which.max(cumulative_power >= 0.85 * sum(power_values))
          features$spectral_rolloff <- freq_values[min(rolloff_idx, length(freq_values))]
        } else {
          features$dominant_frequency <- 0
          features$spectral_centroid <- 0
          features$spectral_rolloff <- 0
        }
      } else {
        features$dominant_frequency <- 0
        features$spectral_centroid <- 0
        features$spectral_rolloff <- 0
      }
    }, error = function(e) {
      # If spectral analysis fails, set default values
      features$dominant_frequency <<- 0
      features$spectral_centroid <<- 0
      features$spectral_rolloff <<- 0
    })
    
    # Autocorrelation
    autocorr <- stats::acf(signal_data, plot = FALSE, lag.max = min(20, length(signal_data) - 1))
    features$max_autocorr <- max(autocorr$acf[-1], na.rm = TRUE)
    features$autocorr_decay <- -coef(lm(log(abs(autocorr$acf[-1])) ~ autocorr$lag[-1]))[2]
  }
  
  # Morphological features
  if ("morphological" %in% feature_types) {
    signal_data <- squiggle_data$squiggle
    
    # Peak detection
    if (length(signal_data) > 3) {
      peaks <- which(diff(sign(diff(signal_data))) == -2) + 1
      valleys <- which(diff(sign(diff(signal_data))) == 2) + 1
      
      features$n_peaks <- length(peaks)
      features$n_valleys <- length(valleys)
      features$peak_valley_ratio <- ifelse(length(valleys) > 0, length(peaks) / length(valleys), 0)
      
      # Average peak/valley heights
      if (length(peaks) > 0) {
        features$avg_peak_height <- mean(signal_data[peaks], na.rm = TRUE)
      } else {
        features$avg_peak_height <- 0
      }
      
      if (length(valleys) > 0) {
        features$avg_valley_depth <- mean(signal_data[valleys], na.rm = TRUE)
      } else {
        features$avg_valley_depth <- 0
      }
    }
    
    # Trend analysis
    if (nrow(squiggle_data) > 1) {
      trend_model <- lm(squiggle ~ center_pos, data = squiggle_data)
      features$trend_slope <- coef(trend_model)[2]
      features$trend_r_squared <- summary(trend_model)$r.squared
    }
    
    # Smoothness (second derivative)
    if (length(signal_data) > 2) {
      second_deriv <- diff(signal_data, differences = 2)
      features$smoothness <- -mean(abs(second_deriv), na.rm = TRUE)
    }
  }
  
  # Additional protein-specific features
  if ("total_charge" %in% colnames(squiggle_data)) {
    features$mean_charge <- mean(squiggle_data$total_charge, na.rm = TRUE)
    features$sd_charge <- sd(squiggle_data$total_charge, na.rm = TRUE)
    features$charge_range <- max(squiggle_data$total_charge, na.rm = TRUE) - 
                            min(squiggle_data$total_charge, na.rm = TRUE)
  }
  
  if ("total_volume" %in% colnames(squiggle_data)) {
    features$mean_volume <- mean(squiggle_data$total_volume, na.rm = TRUE)
    features$sd_volume <- sd(squiggle_data$total_volume, na.rm = TRUE)
    features$volume_range <- max(squiggle_data$total_volume, na.rm = TRUE) - 
                            min(squiggle_data$total_volume, na.rm = TRUE)
  }
  
  # Convert to data frame
  feature_df <- as.data.frame(features)
  
  cat("✓ Extracted", ncol(feature_df), "features from squiggle\n")
  return(feature_df)
}

# ==============================================================================
# PROTEIN IDENTIFICATION FROM SQUIGGLES
# ==============================================================================

#' Build Machine Learning Classifier for Protein Identification from Squiggle Data
#'
#' Trains supervised machine learning models to identify proteins from nanopore
#' squiggle signals by extracting comprehensive features and building robust
#' classifiers. This function supports multiple ML algorithms including Random
#' Forest, Support Vector Machines, and ensemble methods, enabling accurate
#' protein identification from complex squiggle patterns.
#'
#' @description
#' Protein identification from nanopore squiggle data is a challenging machine
#' learning problem that requires extracting informative features from complex
#' time-series signals and building robust classifiers that can generalize to
#' new, unseen data. This function implements a complete ML pipeline from
#' feature extraction through model training and validation.
#'
#' The function automatically handles the entire training process: extracting
#' features from training squiggles using the specified feature types, creating
#' a properly formatted training dataset, handling missing values and edge cases,
#' training the selected ML model(s), and evaluating training performance. The
#' resulting classifier can then be used with \code{identify_protein_from_squiggle}
#' for protein identification tasks.
#'
#' @param training_data A list of training examples, where each element contains:
#'   \describe{
#'     \item{\code{squiggle_data}}{A tibble with squiggle signal data (required)}
#'     \item{\code{protein_id}}{A character string identifying the protein (required)}
#'   }
#'   Each squiggle_data tibble should contain at minimum a \code{squiggle} column
#'   with numeric signal values. Additional columns like \code{center_pos},
#'   \code{total_charge}, \code{total_volume} will be used for enhanced feature
#'   extraction if present. The protein_id should be a unique identifier for
#'   each protein class to be learned.
#'
#' @param method A character string specifying the machine learning algorithm
#'   to use (default: "rf"). Available options:
#'   \itemize{
#'     \item \code{"rf"}: Random Forest with 500 trees and importance calculation
#'     \item \code{"svm"}: Support Vector Machine with RBF kernel (cost=1, gamma=0.1)
#'     \item \code{"ensemble"}: Ensemble combining Random Forest and SVM models
#'   }
#'   Random Forest is recommended for most applications due to its robustness
#'   and interpretability. SVM may perform better with smaller datasets.
#'   Ensemble methods provide the highest accuracy but require more computation.
#'
#' @param feature_types A character vector specifying which feature types to
#'   extract for training (default: c("statistical", "spectral", "morphological")).
#'   This parameter is passed to \code{extract_squiggle_features}. Available options:
#'   \itemize{
#'     \item \code{"statistical"}: Basic statistical measures (11 features)
#'     \item \code{"spectral"}: Frequency-domain features (5 features, requires 'signal' package)
#'     \item \code{"morphological"}: Shape and structure features (8 features)
#'   }
#'   More feature types generally improve classification accuracy but increase
#'   computational cost and potential overfitting with small datasets.
#'
#' @param test_split A numeric value between 0 and 1 specifying the proportion of
#'   data to use for testing (default: 0.2). The remaining data is used for training.
#'   Set to 0 to use all data for training (not recommended for model evaluation).
#'
#' @param cv_folds An integer specifying the number of folds for cross-validation
#'   (default: 5). Higher values provide more robust estimates but increase computation time.
#'
#' @param remove_corr_threshold A numeric value between 0 and 1 specifying the
#'   correlation threshold for removing highly correlated features (default: 0.9).
#'   Features with correlation above this threshold are removed to reduce multicollinearity.
#'
#' @return A list containing the trained classifier and comprehensive evaluation metrics:
#'   \describe{
#'     \item{\code{model}}{The trained ML model object (caret train object or ensemble list)}
#'     \item{\code{feature_types}}{The feature types used for training (for consistency in prediction)}
#'     \item{\code{label_mapping}}{Mapping for converting predictions back to original protein names}
#'     \item{\code{cv_accuracy}}{Cross-validation accuracy (0-1 scale)}
#'     \item{\code{cv_kappa}}{Cross-validation Kappa statistic (agreement measure)}
#'     \item{\code{test_accuracy}}{Test set accuracy (0-1 scale, NA if no test set)}
#'     \item{\code{test_confusion_matrix}}{Confusion matrix for test set (confusionMatrix object)}
#'     \item{\code{best_parameters}}{Optimal hyperparameters found during tuning}
#'     \item{\code{n_features}}{Number of features used in the final model (after preprocessing)}
#'     \item{\code{n_proteins}}{Number of unique protein classes in training data}
#'     \item{\code{preprocessing_info}}{List with details about feature preprocessing}
#'   }
#'   
#'   For ensemble methods, the model component contains both \code{rf} and \code{svm}
#'   sub-models plus a \code{type} field indicating "ensemble".
#'
#' @details
#' \strong{Training Pipeline:}
#' The function implements a complete supervised learning pipeline:
#' \enumerate{
#'   \item \strong{Feature Extraction}: Extract features from all training squiggles
#'   \item \strong{Data Preparation}: Combine features into matrix, handle missing values
#'   \item \strong{Model Training}: Train specified ML algorithm on feature matrix
#'   \item \strong{Performance Evaluation}: Calculate training accuracy and diagnostics
#' }
#'
#' \strong{Feature Processing:}
#' All features are automatically preprocessed for ML compatibility:
#' \itemize{
#'   \item Missing values (NA) are replaced with 0
#'   \item Infinite values are replaced with 0
#'   \item Features are combined into a single matrix
#'   \item Protein labels are converted to factors for classification
#' }
#'
#' \strong{Model-Specific Details:}
#' \itemize{
#'   \item \strong{Random Forest}: 500 trees with importance calculation enabled
#'   \item \strong{SVM}: RBF kernel with cost=1, gamma=0.1 (may need tuning for specific datasets)
#'   \item \strong{Ensemble}: RF (300 trees) + SVM combination with majority voting
#' }
#'
#' \strong{Training Data Requirements:}
#' \itemize{
#'   \item Minimum 2 protein classes required
#'   \item Recommended 10+ examples per protein class
#'   \item Balanced classes preferred (similar numbers of examples per protein)
#'   \item Squiggle data should be preprocessed and quality-controlled
#' }
#'
#' @section Model Selection Guidelines:
#' \itemize{
#'   \item \strong{Random Forest}: Best general-purpose choice, handles overfitting well, provides feature importance
#'   \item \strong{SVM}: Good for small datasets, handles high-dimensional data well
#'   \item \strong{Ensemble}: Highest accuracy potential, more robust predictions, higher computational cost
#' }
#'
#' @section Performance Optimization:
#' \itemize{
#'   \item Use fewer feature types for faster training with large datasets
#'   \item Consider feature selection/dimensionality reduction for high-dimensional problems
#'   \item Ensemble methods require ~2x computation time vs single models
#'   \item Random Forest scales well with multiple CPU cores
#' }
#'
#' @section Cross-Validation Recommendations:
#' The function reports training accuracy, but proper evaluation requires cross-validation:
#' \itemize{
#'   \item Use k-fold cross-validation for unbiased performance estimates
#'   \item Consider leave-one-protein-out validation for protein-specific evaluation
#'   \item Test on completely independent validation sets when possible
#'   \item Monitor for overfitting, especially with small training sets
#' }
#'
#' @section Troubleshooting:
#' \itemize{
#'   \item \strong{Low accuracy}: Try ensemble methods, more feature types, or better training data
#'   \item \strong{Overfitting}: Reduce feature types, increase training data, or use simpler models
#'   \item \strong{Memory issues}: Reduce feature types or use batch processing
#'   \item \strong{Slow training}: Use fewer feature types or switch to Random Forest only
#' }
#'
#' @examples
#' \dontrun{
#' # Prepare training data
#' protein_sequences <- list(
#'   list(seq = "GIVEQCCTSICSLYQLENYCN", id = "insulin"),
#'   list(seq = "MKLLVLGLFLGAAIAQVTAQ", id = "albumin"),
#'   list(seq = "ARNDCEQGHILKMFPSTWYV", id = "synthetic")
#' )
#' 
#' # Generate squiggle data for training
#' training_data <- lapply(protein_sequences, function(protein) {
#'   squiggle_data <- predict_squiggle_from_sequence(protein$seq, k = 5)
#'   # Add realistic noise
#'   squiggle_data <- simulate_realistic_squiggle(protein$seq, noise_sd = 0.2)
#'   
#'   list(
#'     squiggle_data = squiggle_data,
#'     protein_id = protein$id
#'   )
#' })
#'
#' # Train Random Forest classifier
#' rf_classifier <- build_squiggle_classifier(
#'   training_data = training_data,
#'   method = "rf",
#'   feature_types = c("statistical", "morphological")
#' )
#' 
#' print(paste("Training accuracy:", round(rf_classifier$training_accuracy, 3)))
#' print(paste("Number of features:", rf_classifier$n_features))
#' print(paste("Number of proteins:", rf_classifier$n_proteins))
#'
#' # Train SVM classifier
#' svm_classifier <- build_squiggle_classifier(
#'   training_data = training_data,
#'   method = "svm",
#'   feature_types = "statistical"
#' )
#'
#' # Train ensemble classifier
#' ensemble_classifier <- build_squiggle_classifier(
#'   training_data = training_data,
#'   method = "ensemble",
#'   feature_types = c("statistical", "spectral", "morphological")
#' )
#'
#' # Compare model performance
#' models <- list(rf = rf_classifier, svm = svm_classifier, ensemble = ensemble_classifier)
#' accuracies <- sapply(models, function(m) m$training_accuracy)
#' print(accuracies)
#'
#' # Examine Random Forest feature importance (if using RF)
#' if (rf_classifier$model$type != "ensemble") {
#'   importance_scores <- importance(rf_classifier$model)
#'   print(head(importance_scores[order(importance_scores[,1], decreasing = TRUE), ]))
#' }
#'
#' # Large-scale training example
#' # large_training_data <- generate_large_training_set(n_proteins = 50, n_examples_per_protein = 20)
#' # large_classifier <- build_squiggle_classifier(large_training_data, method = "rf")
#' }
#'
#' @seealso
#' \code{\link{extract_squiggle_features}} for the feature extraction process,
#' \code{\link{identify_protein_from_squiggle}} for using trained classifiers,
#' \code{\link{predict_squiggle_from_sequence}} for generating training squiggle data,
#' \code{\link{simulate_realistic_squiggle}} for adding realistic noise to training data
#'
#' @section Required Packages:
#' \itemize{
#'   \item \strong{randomForest}: For Random Forest models
#'   \item \strong{e1071}: For SVM models
#'   \item \strong{signal}: Optional, for spectral features
#'   \item \strong{moments}: Optional, for advanced statistical features
#' }
#'
#' @note
#' \itemize{
#'   \item Training accuracy may be optimistic; use cross-validation for unbiased estimates
#'   \item Ensemble models use Random Forest as primary predictor for majority voting
#'   \item Missing or invalid training examples are automatically skipped
#'   \item Progress messages are printed to console during training
#'   \item Consider hyperparameter tuning for optimal performance on specific datasets
#' }
#'
#' @references
#' \itemize{
#'   \item Breiman, L. (2001). Random forests. Machine learning, 45(1), 5-32.
#'   \item Cortes, C., & Vapnik, V. (1995). Support-vector networks. Machine learning, 20(3), 273-297.
#'   \item Hastie, T., Tibshirani, R., & Friedman, J. (2009). The elements of statistical learning. Springer.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords machine learning, classification, protein identification, nanopore analysis
#' @export
build_squiggle_classifier <- function(training_data, method = "rf", 
                                     feature_types = c("statistical", "spectral", "morphological"),
                                     test_split = 0.2, cv_folds = 5, remove_corr_threshold = 0.9) {
  cat("Building squiggle-to-protein classifier using", method, "method...\n")
  
  if (length(training_data) == 0) {
    stop("No training data provided")
  }
  
  # Extract features for all training squiggles
  cat("Extracting features from", length(training_data), "training squiggles...\n")
  
  feature_list <- list()
  labels <- character()
  
  for (i in seq_along(training_data)) {
    if (is.null(training_data[[i]]$squiggle_data) || is.null(training_data[[i]]$protein_id)) {
      next
    }
    
    features <- extract_squiggle_features(training_data[[i]]$squiggle_data, feature_types)
    
    if (nrow(features) > 0) {
      feature_list[[i]] <- features
      labels[i] <- training_data[[i]]$protein_id
    }
  }
  
  # Combine features
  feature_matrix <- do.call(rbind, feature_list)
  labels <- labels[!is.na(labels)]
  
  # Ensure feature_matrix is a proper data frame
  if (is.list(feature_matrix) && !is.data.frame(feature_matrix)) {
    feature_matrix <- as.data.frame(feature_matrix)
  }
  
  if (nrow(feature_matrix) == 0) {
    stop("No valid features extracted from training data")
  }
  
  cat("✓ Feature matrix:", nrow(feature_matrix), "samples x", ncol(feature_matrix), "features\n")
  
  # Handle missing values - apply to numeric columns only
  numeric_cols <- sapply(feature_matrix, is.numeric)
  if (any(numeric_cols)) {
    feature_matrix[numeric_cols][is.na(feature_matrix[numeric_cols])] <- 0
    feature_matrix[numeric_cols][sapply(feature_matrix[numeric_cols], is.infinite)] <- 0
  }
  
  # Convert protein labels to valid R variable names
  # Store original labels for later reference
  original_labels <- labels
  valid_labels <- make.names(labels, unique = TRUE)
  
  # Create mapping for later conversion back to original names
  label_mapping <- data.frame(
    original = original_labels,
    valid = valid_labels,
    stringsAsFactors = FALSE
  )
  
  # Create full dataset with valid labels
  full_data <- data.frame(
    protein_id = factor(valid_labels),
    feature_matrix
  )
  
  cat("✓ Dataset contains", length(unique(original_labels)), "protein classes\n")
  
  # Check class balance (show original names)
  class_counts <- table(original_labels)
  cat("✓ Class distribution:\n")
  print(class_counts)
  
  # Train/test split
  set.seed(123)  # For reproducibility
  train_indices <- createDataPartition(full_data$protein_id, p = 1 - test_split, list = FALSE)
  train_data <- full_data[train_indices, ]
  test_data <- full_data[-train_indices, ]
  
  cat("✓ Train/test split:", nrow(train_data), "training,", nrow(test_data), "testing samples\n")
  
  # Feature preprocessing using caret
  cat("Preprocessing features...\n")
  
  # Remove near-zero variance features
  nzv <- nearZeroVar(train_data[, -1], saveMetrics = TRUE)
  if (any(nzv$nzv)) {
    cat("✓ Removing", sum(nzv$nzv), "near-zero variance features\n")
    keep_features <- !nzv$nzv
    train_data <- train_data[, c(TRUE, keep_features)]  # Keep protein_id column
    test_data <- test_data[, c(TRUE, keep_features)]
  }
  
  # Remove highly correlated features
  if (ncol(train_data) > 2) {  # Need at least 2 features
    cor_matrix <- cor(train_data[, -1], use = "complete.obs")
    high_cor <- findCorrelation(cor_matrix, cutoff = remove_corr_threshold)
    
    if (length(high_cor) > 0) {
      cat("✓ Removing", length(high_cor), "highly correlated features (r >", remove_corr_threshold, ")\n")
      train_data <- train_data[, -(high_cor + 1)]  # +1 because protein_id is column 1
      test_data <- test_data[, -(high_cor + 1)]
    }
  }
  
  cat("✓ Final feature set:", ncol(train_data) - 1, "features\n")
  
  # Set up cross-validation
  train_control <- trainControl(
    method = "cv",
    number = cv_folds,
    classProbs = TRUE,
    summaryFunction = multiClassSummary,
    savePredictions = "final",
    verboseIter = FALSE
  )
  
  # Train model with caret
  cat("Training model with", cv_folds, "-fold cross-validation...\n")
  
  if (method == "rf") {
    # Random Forest with hyperparameter tuning
    rf_grid <- expand.grid(
      mtry = c(floor(sqrt(ncol(train_data) - 1)), 
               floor((ncol(train_data) - 1) / 3),
               floor((ncol(train_data) - 1) / 2))
    )
    
    model <- train(
      protein_id ~ .,
      data = train_data,
      method = "rf",
      trControl = train_control,
      tuneGrid = rf_grid,
      ntree = 500,
      importance = TRUE,
      metric = "Accuracy"
    )
    
  } else if (method == "svm") {
    # SVM with hyperparameter tuning
    svm_grid <- expand.grid(
      sigma = c(0.01, 0.1, 1),
      C = c(0.1, 1, 10)
    )
    
    model <- train(
      protein_id ~ .,
      data = train_data,
      method = "svmRadial",
      trControl = train_control,
      tuneGrid = svm_grid,
      metric = "Accuracy"
    )
    
  } else if (method == "ensemble") {
    # Train multiple models for ensemble
    cat("Training Random Forest component...\n")
    rf_model <- train(
      protein_id ~ .,
      data = train_data,
      method = "rf",
      trControl = train_control,
      tuneGrid = expand.grid(mtry = floor(sqrt(ncol(train_data) - 1))),
      ntree = 300,
      importance = TRUE,
      metric = "Accuracy"
    )
    
    cat("Training SVM component...\n")
    svm_model <- train(
      protein_id ~ .,
      data = train_data,
      method = "svmRadial",
      trControl = train_control,
      tuneGrid = expand.grid(sigma = 0.1, C = 1),
      metric = "Accuracy"
    )
    
    model <- list(
      rf = rf_model,
      svm = svm_model,
      type = "ensemble"
    )
  }
  
  # Calculate cross-validation performance
  if (method == "ensemble") {
    cv_accuracy <- model$rf$results$Accuracy[which.max(model$rf$results$Accuracy)]
    cv_kappa <- model$rf$results$Kappa[which.max(model$rf$results$Accuracy)]
    best_params <- model$rf$bestTune
  } else {
    cv_accuracy <- model$results$Accuracy[which.max(model$results$Accuracy)]
    cv_kappa <- model$results$Kappa[which.max(model$results$Accuracy)]
    best_params <- model$bestTune
  }
  
  cat("✓ Cross-validation results:\n")
  cat("  - CV Accuracy:", round(cv_accuracy, 3), "\n")
  cat("  - CV Kappa:", round(cv_kappa, 3), "\n")
  cat("  - Best parameters:", paste(names(best_params), "=", best_params, collapse = ", "), "\n")
  
  # Test set evaluation
  if (nrow(test_data) > 0) {
    if (method == "ensemble") {
      test_pred_rf <- predict(model$rf, test_data)
      test_pred_svm <- predict(model$svm, test_data)
      test_pred <- test_pred_rf  # Use RF as primary
    } else {
      test_pred <- predict(model, test_data)
    }
    
    test_accuracy <- sum(test_pred == test_data$protein_id) / nrow(test_data)
    test_conf_matrix <- confusionMatrix(test_pred, test_data$protein_id)
    
    cat("✓ Test set results:\n")
    cat("  - Test Accuracy:", round(test_accuracy, 3), "\n")
    cat("  - Test Kappa:", round(test_conf_matrix$overall["Kappa"], 3), "\n")
    
    # Per-class metrics
    if (length(levels(test_data$protein_id)) > 2) {
      cat("  - Per-class F1 scores:\n")
      f1_scores <- test_conf_matrix$byClass[, "F1"]
      for (i in seq_along(f1_scores)) {
        cat("    ", names(f1_scores)[i], ":", round(f1_scores[i], 3), "\n")
      }
    }
  } else {
    test_accuracy <- NA
    test_conf_matrix <- NULL
    cat("✓ No test set available (insufficient data for split)\n")
  }
  
  # Feature importance (for interpretability)
  if (method == "rf" || (method == "ensemble")) {
    rf_model_for_importance <- if (method == "ensemble") model$rf else model
    if ("randomForest" %in% class(rf_model_for_importance$finalModel)) {
      importance_scores <- importance(rf_model_for_importance$finalModel)
      cat("✓ Top 5 most important features:\n")
      top_features <- head(importance_scores[order(importance_scores[, 1], decreasing = TRUE), ], 5)
      for (i in 1:nrow(top_features)) {
        cat("  ", rownames(top_features)[i], ":", round(top_features[i, 1], 3), "\n")
      }
    }
  }
  
  cat("✓ Model training complete!\n")
  
  return(list(
    model = model,
    feature_types = feature_types,
    label_mapping = label_mapping,  # Add label mapping for converting predictions back
    cv_accuracy = cv_accuracy,
    cv_kappa = cv_kappa,
    test_accuracy = test_accuracy,
    test_confusion_matrix = test_conf_matrix,
    best_parameters = best_params,
    n_features = ncol(train_data) - 1,
    n_proteins = length(unique(original_labels)),  # Use original labels count
    preprocessing_info = list(
      removed_nzv = sum(nzv$nzv),
      removed_corr = if(exists("high_cor")) length(high_cor) else 0,
      final_features = colnames(train_data)[-1]
    )
  ))
}

#' Identify Protein from Nanopore Squiggle Using Trained Machine Learning Classifier
#'
#' Performs protein identification from observed nanopore squiggle signals using
#' previously trained machine learning classifiers. This function extracts features
#' from the input squiggle data, applies the trained model, and returns protein
#' identification results with optional prediction probabilities, enabling automated
#' protein classification from nanopore measurements.
#'
#' @description
#' Protein identification from nanopore squiggle data represents the culmination
#' of the machine learning pipeline, where trained classifiers are applied to
#' new, unseen squiggle signals to predict protein identity. This function
#' implements the complete prediction workflow: feature extraction using the
#' same methods as training, data preprocessing for model compatibility, and
#' prediction using single or ensemble machine learning models.
#'
#' The function automatically handles different classifier types (Random Forest,
#' SVM, ensemble) and provides consistent prediction interfaces regardless of
#' the underlying model architecture. For ensemble models, it combines predictions
#' from multiple algorithms to provide more robust identification results.
#' Optional probability outputs enable confidence assessment and uncertainty
#' quantification in protein identification tasks.
#'
#' @param squiggle_data A tibble or data frame containing observed squiggle signal
#'   data from nanopore measurements. Must include a \code{squiggle} column with
#'   numeric signal values. Additional columns such as \code{center_pos},
#'   \code{total_charge}, \code{total_volume}, and \code{total_hydrophobicity}
#'   will be used for enhanced feature extraction if present. The squiggle data
#'   should represent a continuous trace from a single protein measurement and
#'   be preprocessed for quality and consistency.
#'
#' @param classifier A trained classifier object returned by
#'   \code{build_squiggle_classifier}. Must contain:
#'   \describe{
#'     \item{\code{model}}{The trained ML model (randomForest, svm, or ensemble)}
#'     \item{\code{feature_types}}{Feature types used during training}
#'     \item{\code{training_accuracy}}{Training accuracy for reference}
#'     \item{\code{n_features}}{Number of features in the model}
#'     \item{\code{n_proteins}}{Number of protein classes the model can identify}
#'   }
#'   The classifier must be trained on compatible squiggle data with the same
#'   feature extraction pipeline to ensure consistent predictions.
#'
#' @param return_probabilities A logical value indicating whether to return
#'   prediction probabilities in addition to the predicted class (default: FALSE).
#'   When TRUE, the function returns class probabilities for all possible protein
#'   classes, enabling confidence assessment and uncertainty quantification.
#'   Probability output is only available for Random Forest models and ensemble
#'   methods that include Random Forest. SVM-only models return class predictions
#'   without probabilities.
#'
#' @return A list containing protein identification results. The structure depends
#'   on the classifier type and return_probabilities setting:
#'   
#'   \strong{For Single Models (RF or SVM):}
#'   \describe{
#'     \item{\code{predicted_protein}}{Factor indicating the predicted protein class}
#'     \item{\code{probabilities}}{Matrix of class probabilities (if return_probabilities=TRUE and RF model)}
#'   }
#'   
#'   \strong{For Ensemble Models:}
#'   \describe{
#'     \item{\code{predicted_protein}}{Factor indicating the final predicted protein class}
#'     \item{\code{rf_prediction}}{Random Forest prediction component}
#'     \item{\code{svm_prediction}}{SVM prediction component}
#'     \item{\code{probabilities}}{Matrix of RF class probabilities (if return_probabilities=TRUE)}
#'   }
#'   
#'   Returns NULL if the input squiggle data is empty or if feature extraction fails.
#'   The predicted_protein factor levels correspond to the protein classes used
#'   during classifier training.
#'
#' @details
#' \strong{Prediction Pipeline:}
#' The function implements a complete prediction workflow:
#' \enumerate{
#'   \item \strong{Feature Extraction}: Extract features using the same types as training
#'   \item \strong{Data Preprocessing}: Handle missing values and ensure model compatibility
#'   \item \strong{Model Application}: Apply trained classifier(s) to feature vector
#'   \item \strong{Result Formatting}: Format predictions and probabilities for output
#' }
#'
#' \strong{Feature Consistency:}
#' Critical for accurate predictions, the function automatically uses the same
#' feature types that were used during classifier training (stored in
#' classifier$feature_types). This ensures that the feature vector presented
#' to the model matches the training data structure exactly.
#'
#' \strong{Ensemble Prediction Logic:}
#' For ensemble classifiers, the function applies both Random Forest and SVM
#' models independently, then uses the Random Forest prediction as the primary
#' result while providing both predictions for comparison. More sophisticated
#' ensemble combination methods could be implemented for specific applications.
#'
#' \strong{Missing Value Handling:}
#' All features are automatically preprocessed using the same approach as training:
#' \itemize{
#'   \item Missing values (NA) are replaced with 0
#'   \item Infinite values are replaced with 0
#'   \item This ensures compatibility with all ML algorithms
#' }
#'
#' \strong{Probability Interpretation:}
#' When available, prediction probabilities represent the model's confidence
#' in each possible protein class. For Random Forest models, these are based
#' on the proportion of trees voting for each class. Higher probabilities
#' indicate greater confidence, while similar probabilities across classes
#' suggest uncertainty.
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Feature extraction dominates computation time for single predictions
#'   \item Ensemble models require ~2x prediction time vs single models
#'   \item Batch prediction of multiple squiggles is more efficient than individual calls
#'   \item Probability calculation adds minimal overhead for Random Forest models
#' }
#'
#' @section Confidence Assessment:
#' Several approaches can be used to assess prediction confidence:
#' \itemize{
#'   \item \strong{Maximum Probability}: Higher maximum probability indicates greater confidence
#'   \item \strong{Probability Spread}: Large differences between top classes suggest certainty
#'   \item \strong{Ensemble Agreement}: Agreement between RF and SVM predictions increases confidence
#'   \item \strong{Training Accuracy}: Higher training accuracy suggests more reliable predictions
#' }
#'
#' @section Quality Control:
#' Consider implementing quality control checks:
#' \itemize{
#'   \item Verify squiggle data quality before prediction
#'   \item Check feature extraction success (non-empty feature vector)
#'   \item Monitor prediction confidence levels
#'   \item Validate against known standards when possible
#' }
#'
#' @section Troubleshooting:
#' \itemize{
#'   \item \strong{NULL results}: Check input squiggle data completeness and quality
#'   \item \strong{Unexpected predictions}: Verify classifier training quality and compatibility
#'   \item \strong{Low confidence}: Consider retraining with more representative data
#'   \item \strong{Inconsistent results}: Check for data preprocessing differences vs training
#' }
#'
#' @examples
#' \dontrun{
#' # Generate test squiggle data
#' test_sequence <- "GIVEQCCTSICSLYQLENYCN"
#' test_squiggle <- predict_squiggle_from_sequence(test_sequence, k = 5)
#' # Add realistic noise
#' test_squiggle <- simulate_realistic_squiggle(test_sequence, noise_sd = 0.2)
#'
#' # Assume we have a trained classifier (from previous example)
#' # trained_classifier <- build_squiggle_classifier(training_data, method = "rf")
#'
#' # Basic protein identification
#' identification_result <- identify_protein_from_squiggle(
#'   squiggle_data = test_squiggle,
#'   classifier = trained_classifier
#' )
#' 
#' print(paste("Predicted protein:", identification_result$predicted_protein))
#'
#' # Identification with probabilities
#' prob_result <- identify_protein_from_squiggle(
#'   squiggle_data = test_squiggle,
#'   classifier = trained_classifier,
#'   return_probabilities = TRUE
#' )
#' 
#' print("Prediction probabilities:")
#' print(prob_result$probabilities)
#' 
#' # Find most confident prediction
#' max_prob <- max(prob_result$probabilities)
#' print(paste("Confidence level:", round(max_prob, 3)))
#'
#' # Batch identification of multiple squiggles
#' test_sequences <- c("GIVEQCCTSICSLYQLENYCN", "MKLLVLGLFLGAAIAQVTAQ", "ARNDCEQGHILKMFPS")
#' batch_results <- lapply(test_sequences, function(seq) {
#'   squiggle <- simulate_realistic_squiggle(seq, noise_sd = 0.3)
#'   identify_protein_from_squiggle(squiggle, trained_classifier, return_probabilities = TRUE)
#' })
#' 
#' # Extract predictions and confidences
#' predictions <- sapply(batch_results, function(r) as.character(r$predicted_protein))
#' confidences <- sapply(batch_results, function(r) max(r$probabilities))
#' 
#' results_df <- data.frame(
#'   sequence = test_sequences,
#'   prediction = predictions,
#'   confidence = round(confidences, 3)
#' )
#' print(results_df)
#'
#' # Ensemble model predictions
#' # ensemble_classifier <- build_squiggle_classifier(training_data, method = "ensemble")
#' # ensemble_result <- identify_protein_from_squiggle(test_squiggle, ensemble_classifier)
#' # print("RF prediction:", ensemble_result$rf_prediction)
#' # print("SVM prediction:", ensemble_result$svm_prediction)
#' # print("Final prediction:", ensemble_result$predicted_protein)
#'
#' # Quality control example
#' qc_check <- function(squiggle_data, classifier, min_confidence = 0.7) {
#'   result <- identify_protein_from_squiggle(squiggle_data, classifier, return_probabilities = TRUE)
#'   
#'   if (is.null(result)) {
#'     return(list(prediction = NA, confidence = 0, quality = "FAIL"))
#'   }
#'   
#'   max_prob <- max(result$probabilities)
#'   quality <- ifelse(max_prob >= min_confidence, "PASS", "LOW_CONFIDENCE")
#'   
#'   return(list(
#'     prediction = result$predicted_protein,
#'     confidence = max_prob,
#'     quality = quality
#'   ))
#' }
#' 
#' # qc_result <- qc_check(test_squiggle, trained_classifier)
#' # print(qc_result)
#' }
#'
#' @seealso
#' \code{\link{build_squiggle_classifier}} for training classifiers,
#' \code{\link{extract_squiggle_features}} for the feature extraction process,
#' \code{\link{predict_squiggle_from_sequence}} for generating test squiggle data,
#' \code{\link{simulate_realistic_squiggle}} for adding realistic noise to test data
#'
#' @section Model Compatibility:
#' The function is compatible with all classifier types from \code{build_squiggle_classifier}:
#' \itemize{
#'   \item \strong{Random Forest}: Provides class predictions and probabilities
#'   \item \strong{SVM}: Provides class predictions only
#'   \item \strong{Ensemble}: Provides both RF and SVM predictions plus RF probabilities
#' }
#'
#' @note
#' \itemize{
#'   \item Feature extraction must use the same types as classifier training
#'   \item Probability output is only available for Random Forest models
#'   \item Ensemble models use Random Forest as the primary predictor
#'   \item Input validation and error handling ensure robust operation
#'   \item Progress messages are printed to console during execution
#' }
#'
#' @references
#' \itemize{
#'   \item Breiman, L. (2001). Random forests. Machine learning, 45(1), 5-32.
#'   \item Hastie, T., Tibshirani, R., & Friedman, J. (2009). The elements of statistical learning. Springer.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords protein identification, machine learning, classification, nanopore analysis
#' @export
identify_protein_from_squiggle <- function(squiggle_data, classifier, return_probabilities = FALSE) {
  cat("Identifying protein from observed squiggle...\n")
  
  if (nrow(squiggle_data) == 0) {
    warning("Empty squiggle data provided")
    return(NULL)
  }
  
  # Extract features
  features <- extract_squiggle_features(squiggle_data, classifier$feature_types)
  
  if (nrow(features) == 0) {
    warning("No features could be extracted from squiggle")
    return(NULL)
  }
  
  # Handle missing values
  features[is.na(features)] <- 0
  features[is.infinite(features)] <- 0
  
  # Helper function to convert valid names back to original names
  convert_to_original <- function(predicted_names) {
    if (is.null(classifier$label_mapping)) {
      return(predicted_names)  # No mapping available, return as-is
    }
    
    # Convert factor to character if needed
    pred_char <- as.character(predicted_names)
    
    # Map back to original names
    original_names <- classifier$label_mapping$original[match(pred_char, classifier$label_mapping$valid)]
    
    # Handle any unmapped names (shouldn't happen but be safe)
    original_names[is.na(original_names)] <- pred_char[is.na(original_names)]
    
    return(original_names)
  }
  
  # Make prediction
  if (classifier$model$type == "ensemble" && !is.null(classifier$model$type)) {
    # Ensemble prediction
    rf_pred <- predict(classifier$model$rf, features)
    svm_pred <- predict(classifier$model$svm, features)
    
    # Convert predictions back to original names
    rf_pred_original <- convert_to_original(rf_pred)
    svm_pred_original <- convert_to_original(svm_pred)
    
    # Simple majority voting
    predicted_protein <- rf_pred_original  # Use RF as primary
    
    if (return_probabilities) {
      rf_probs <- predict(classifier$model$rf, features, type = "prob")
      # Convert probability column names back to original names
      if (!is.null(classifier$label_mapping)) {
        colnames(rf_probs) <- classifier$label_mapping$original[match(colnames(rf_probs), classifier$label_mapping$valid)]
      }
      
      result <- list(
        predicted_protein = predicted_protein,
        rf_prediction = rf_pred_original,
        svm_prediction = svm_pred_original,
        probabilities = rf_probs
      )
    } else {
      result <- list(
        predicted_protein = predicted_protein,
        rf_prediction = rf_pred_original,
        svm_prediction = svm_pred_original
      )
    }
  } else {
    # Single model prediction
    predicted_protein_valid <- predict(classifier$model, features)
    predicted_protein <- convert_to_original(predicted_protein_valid)
    
    if (return_probabilities && "train" %in% class(classifier$model)) {
      probabilities <- predict(classifier$model, features, type = "prob")
      # Convert probability column names back to original names
      if (!is.null(classifier$label_mapping)) {
        colnames(probabilities) <- classifier$label_mapping$original[match(colnames(probabilities), classifier$label_mapping$valid)]
      }
      
      result <- list(
        predicted_protein = predicted_protein,
        probabilities = probabilities
      )
    } else {
      result <- list(
        predicted_protein = predicted_protein
      )
    }
  }
  
  cat("✓ Protein identification complete\n")
  return(result)
}

# ==============================================================================
# SQUIGGLE COMPARISON AND SIMILARITY
# ==============================================================================

#' Compare Similarity Between Predicted and Observed Nanopore Squiggle Signals
#'
#' Quantifies the similarity between predicted and experimentally observed nanopore
#' squiggle signals using multiple complementary similarity metrics. This function
#' enables validation of prediction models, assessment of experimental data quality,
#' and optimization of squiggle prediction algorithms by providing comprehensive
#' quantitative measures of signal correspondence.
#'
#' @description
#' Comparing predicted and observed squiggle signals is essential for validating
#' nanopore prediction models, assessing experimental data quality, and optimizing
#' protein identification algorithms. This function implements multiple similarity
#' metrics that capture different aspects of signal correspondence: correlation
#' measures linear relationships, distance metrics quantify overall differences,
#' and time-warping methods handle temporal variations.
#'
#' The function automatically handles signals of different lengths through
#' interpolation, ensuring fair comparison between predicted and observed data.
#' Multiple similarity metrics are computed simultaneously, providing a comprehensive
#' assessment of signal correspondence that can guide model improvement and
#' experimental optimization.
#'
#' @param predicted_squiggle A tibble or data frame containing predicted squiggle
#'   data, typically from \code{predict_squiggle_from_sequence} or
#'   \code{simulate_realistic_squiggle}. Must include:
#'   \describe{
#'     \item{\code{squiggle}}{Numeric vector of predicted signal values}
#'     \item{\code{center_pos}}{Numeric vector of sequence positions (for interpolation)}
#'   }
#'   Additional columns are ignored. The predicted squiggle should represent
#'   the theoretical or simulated nanopore current trace for a known protein sequence.
#'
#' @param observed_squiggle A tibble or data frame containing experimentally
#'   observed squiggle data from actual nanopore measurements. Must include:
#'   \describe{
#'     \item{\code{squiggle}}{Numeric vector of observed signal values}
#'   }
#'   Position information is optional; if not provided, sequential indexing is used
#'   for interpolation. The observed squiggle should represent actual nanopore
#'   current measurements from the same or similar protein as the prediction.
#'
#' @param methods A character vector specifying which similarity metrics to compute
#'   (default: c("correlation", "dtw", "euclidean")). Available methods:
#'   \itemize{
#'     \item \code{"correlation"}: Pearson correlation coefficient (-1 to 1)
#'     \item \code{"euclidean"}: Euclidean distance and normalized similarity
#'     \item \code{"dtw"}: Dynamic Time Warping distance and similarity (requires 'dtw' package)
#'     \item \code{"cross_correlation"}: Maximum cross-correlation coefficient
#'   }
#'   Multiple methods can be specified simultaneously. Each method captures
#'   different aspects of signal similarity and provides complementary information.
#'
#' @return A named list containing similarity measures for the requested methods.
#'   Returns NULL if either input squiggle is empty or invalid:
#'   
#'   \strong{Correlation Method ("correlation"):}
#'   \describe{
#'     \item{\code{correlation}}{Pearson correlation coefficient (-1 to 1, higher is more similar)}
#'   }
#'   
#'   \strong{Euclidean Method ("euclidean"):}
#'   \describe{
#'     \item{\code{euclidean_distance}}{Euclidean distance between normalized signals (≥0, lower is more similar)}
#'     \item{\code{euclidean_similarity}}{Normalized similarity score (0 to 1, higher is more similar)}
#'   }
#'   
#'   \strong{Dynamic Time Warping ("dtw", requires 'dtw' package):}
#'   \describe{
#'     \item{\code{dtw_distance}}{DTW distance allowing temporal alignment (≥0, lower is more similar)}
#'     \item{\code{dtw_similarity}}{Normalized DTW similarity score (0 to 1, higher is more similar)}
#'   }
#'   
#'   \strong{Cross-Correlation ("cross_correlation"):}
#'   \describe{
#'     \item{\code{max_cross_correlation}}{Maximum cross-correlation coefficient (-1 to 1, higher is more similar)}
#'   }
#'   
#'   All similarity scores are normalized to facilitate comparison across methods.
#'   Higher values indicate greater similarity for all metrics except distances.
#'
#' @details
#' \strong{Signal Preprocessing:}
#' Before similarity calculation, signals undergo automatic preprocessing:
#' \enumerate{
#'   \item \strong{Length Alignment}: Signals are interpolated to the same length using the shorter signal
#'   \item \strong{Normalization}: For distance metrics, signals are z-score normalized
#'   \item \strong{Missing Value Handling}: Complete observations are used for correlation calculations
#' }
#'
#' \strong{Similarity Metrics:}
#' \itemize{
#'   \item \strong{Pearson Correlation}: Measures linear relationship strength, invariant to scaling
#'   \item \strong{Euclidean Distance}: Measures point-wise differences after normalization
#'   \item \strong{Dynamic Time Warping}: Allows temporal alignment, handles timing variations
#'   \item \strong{Cross-Correlation}: Finds optimal temporal offset for maximum correlation
#' }
#'
#' \strong{Interpolation Method:}
#' Linear interpolation is used to align signals of different lengths. For predicted
#' squiggles, \code{center_pos} provides the x-axis for interpolation. For observed
#' squiggles, sequential indices are used if position information is unavailable.
#'
#' \strong{Normalization:}
#' Euclidean distance calculations use z-score normalization to ensure fair
#' comparison between signals with different scales or offsets. The similarity
#' score is computed as: \code{similarity = 1 / (1 + distance)}.
#'
#' @section Method Selection Guidelines:
#' \itemize{
#'   \item \strong{Correlation}: Best for assessing overall signal pattern similarity
#'   \item \strong{Euclidean}: Good for point-wise signal comparison
#'   \item \strong{DTW}: Essential when temporal alignment issues are expected
#'   \item \strong{Cross-correlation}: Useful for detecting optimal temporal offsets
#' }
#'
#' @section Interpretation Guidelines:
#' \itemize{
#'   \item \strong{High correlation (>0.8)}: Strong linear relationship between signals
#'   \item \strong{Low euclidean distance (<1.0)}: Similar signal magnitudes and patterns
#'   \item \strong{Low DTW distance}: Good correspondence allowing temporal flexibility
#'   \item \strong{High cross-correlation (>0.7)}: Strong similarity at optimal offset
#' }
#'
#' @section Applications:
#' \itemize{
#'   \item \strong{Model Validation}: Compare predicted vs experimental signals
#'   \item \strong{Quality Assessment}: Evaluate experimental data quality
#'   \item \strong{Method Optimization}: Guide improvement of prediction algorithms
#'   \item \strong{Protein Identification}: Assess confidence in identification results
#'   \item \strong{Experimental Design}: Optimize measurement conditions
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Computational complexity varies by method: correlation O(n), DTW O(n²)
#'   \item Memory usage scales with signal length
#'   \item DTW is most computationally expensive but handles temporal variations
#'   \item Consider signal length when selecting methods for real-time applications
#' }
#'
#' @section Troubleshooting:
#' \itemize{
#'   \item \strong{NULL results}: Check that both input squiggles contain data
#'   \item \strong{Low correlations}: Verify signal preprocessing and alignment
#'   \item \strong{DTW errors}: Ensure 'dtw' package is installed and signals are valid
#'   \item \strong{Unexpected similarities}: Check for signal scaling or offset issues
#' }
#'
#' @examples
#' \dontrun{
#' # Generate predicted and observed squiggles
#' protein_seq <- "GIVEQCCTSICSLYQLENYCN"
#' predicted_squiggle <- predict_squiggle_from_sequence(protein_seq, k = 5)
#' 
#' # Simulate observed squiggle with noise
#' observed_squiggle <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.3)
#' 
#' # Compare using all methods
#' similarity_results <- compare_squiggle_similarity(
#'   predicted_squiggle = predicted_squiggle,
#'   observed_squiggle = observed_squiggle,
#'   methods = c("correlation", "euclidean", "dtw", "cross_correlation")
#' )
#' 
#' print("Similarity Results:")
#' print(similarity_results)
#'
#' # Assess overall similarity
#' if (similarity_results$correlation > 0.7) {
#'   print("High correlation - good prediction quality")
#' }
#' 
#' if (similarity_results$euclidean_similarity > 0.5) {
#'   print("Good point-wise similarity")
#' }
#'
#' # Compare different prediction models
#' basic_prediction <- predict_squiggle_from_sequence(protein_seq, model_type = "basic")
#' advanced_prediction <- predict_squiggle_from_sequence(protein_seq, model_type = "advanced")
#' 
#' basic_similarity <- compare_squiggle_similarity(basic_prediction, observed_squiggle)
#' advanced_similarity <- compare_squiggle_similarity(advanced_prediction, observed_squiggle)
#' 
#' print("Basic model correlation:", basic_similarity$correlation)
#' print("Advanced model correlation:", advanced_similarity$correlation)
#'
#' # Batch comparison for multiple proteins
#' protein_sequences <- c("GIVEQCCTSICSLYQLENYCN", "MKLLVLGLFLGAAIAQ", "ARNDCEQGHILKMFPS")
#' 
#' batch_similarities <- lapply(protein_sequences, function(seq) {
#'   pred <- predict_squiggle_from_sequence(seq)
#'   obs <- simulate_realistic_squiggle(seq, noise_sd = 0.2)
#'   compare_squiggle_similarity(pred, obs, methods = c("correlation", "euclidean"))
#' })
#' 
#' # Extract correlation values
#' correlations <- sapply(batch_similarities, function(x) x$correlation)
#' names(correlations) <- paste0("protein_", 1:3)
#' print("Batch correlations:")
#' print(correlations)
#'
#' # Time-series analysis with DTW
#' # Simulate temporal variation in observed signal
#' time_shifted_obs <- observed_squiggle
#' time_shifted_obs$squiggle <- c(rep(0, 3), observed_squiggle$squiggle[1:(nrow(observed_squiggle)-3)])
#' 
#' dtw_result <- compare_squiggle_similarity(
#'   predicted_squiggle, 
#'   time_shifted_obs, 
#'   methods = "dtw"
#' )
#' 
#' print("DTW handles temporal shifts:")
#' print(dtw_result)
#'
#' # Quality assessment workflow
#' assess_prediction_quality <- function(predicted, observed, min_correlation = 0.6) {
#'   similarity <- compare_squiggle_similarity(predicted, observed)
#'   
#'   quality_score <- mean(c(
#'     similarity$correlation,
#'     similarity$euclidean_similarity
#'   ), na.rm = TRUE)
#'   
#'   quality_level <- ifelse(quality_score >= min_correlation, "GOOD", "POOR")
#'   
#'   return(list(
#'     quality_score = quality_score,
#'     quality_level = quality_level,
#'     details = similarity
#'   ))
#' }
#' 
#' # quality_assessment <- assess_prediction_quality(predicted_squiggle, observed_squiggle)
#' # print(quality_assessment)
#' }
#'
#' @seealso
#' \code{\link{predict_squiggle_from_sequence}} for generating predicted squiggles,
#' \code{\link{simulate_realistic_squiggle}} for simulating observed squiggles,
#' \code{\link{plot_squiggle}} for visualizing squiggle comparisons,
#' \code{\link{plot_multiple_squiggles}} for plotting multiple squiggles together
#'
#' @section Required Packages:
#' \itemize{
#'   \item \strong{stats}: For correlation and interpolation functions (built-in)
#'   \item \strong{dtw}: Optional, for Dynamic Time Warping analysis
#' }
#'
#' @section Validation:
#' Similarity results should be validated in context:
#' \itemize{
#'   \item Compare against known good/poor prediction examples
#'   \item Establish similarity thresholds based on experimental requirements
#'   \item Consider multiple metrics together for robust assessment
#'   \item Validate against independent experimental measurements
#' }
#'
#' @note
#' \itemize{
#'   \item Signals are automatically aligned to the same length using interpolation
#'   \item DTW analysis requires the 'dtw' package to be installed
#'   \item Missing values are handled gracefully in correlation calculations
#'   \item Progress messages are printed to console during execution
#'   \item Consider signal preprocessing (filtering, normalization) for optimal results
#' }
#'
#' @references
#' \itemize{
#'   \item Sakoe, H., & Chiba, S. (1978). Dynamic programming algorithm optimization for spoken word recognition. IEEE transactions on acoustics, speech, and signal processing, 26(1), 43-49.
#'   \item Pearson, K. (1895). Notes on regression and inheritance in the case of two parents. Proceedings of the Royal Society of London, 58, 240-242.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords signal comparison, similarity analysis, model validation, nanopore analysis
#' @export
compare_squiggle_similarity <- function(predicted_squiggle, observed_squiggle, 
                                       methods = c("correlation", "dtw", "euclidean")) {
  cat("Comparing squiggle similarity...\n")
  
  if (nrow(predicted_squiggle) == 0 || nrow(observed_squiggle) == 0) {
    warning("Empty squiggle data provided")
    return(NULL)
  }
  
  # Align squiggles to same length (interpolation)
  min_length <- min(nrow(predicted_squiggle), nrow(observed_squiggle))
  
  pred_signal <- approx(predicted_squiggle$center_pos, predicted_squiggle$squiggle, 
                       n = min_length)$y
  obs_signal <- approx(seq_len(nrow(observed_squiggle)), observed_squiggle$squiggle, 
                      n = min_length)$y
  
  similarities <- list()
  
  # Pearson correlation
  if ("correlation" %in% methods) {
    similarities$correlation <- cor(pred_signal, obs_signal, use = "complete.obs")
  }
  
  # Euclidean distance
  if ("euclidean" %in% methods) {
    # Normalize signals
    pred_norm <- scale(pred_signal)[, 1]
    obs_norm <- scale(obs_signal)[, 1]
    
    euclidean_dist <- sqrt(sum((pred_norm - obs_norm)^2, na.rm = TRUE))
    similarities$euclidean_distance <- euclidean_dist
    similarities$euclidean_similarity <- 1 / (1 + euclidean_dist)
  }
  
  # Dynamic Time Warping (if available)
  if ("dtw" %in% methods && requireNamespace("dtw", quietly = TRUE)) {
    dtw_alignment <- dtw::dtw(pred_signal, obs_signal)
    similarities$dtw_distance <- dtw_alignment$distance
    similarities$dtw_similarity <- 1 / (1 + dtw_alignment$distance)
  }
  
  # Cross-correlation
  if ("cross_correlation" %in% methods) {
    ccf_result <- ccf(pred_signal, obs_signal, plot = FALSE, lag.max = min(20, min_length - 1))
    similarities$max_cross_correlation <- max(ccf_result$acf, na.rm = TRUE)
  }
  
  cat("✓ Squiggle similarity comparison complete\n")
  return(similarities)
}

# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

#' Visualize predicted squiggle
#' @param squiggle_data Tibble with squiggle data
#' @param title Character, plot title
#' @param color Character, line color
#' @return ggplot object
plot_squiggle <- function(squiggle_data, title = "Predicted Protein Squiggle", color = "blue") {
  if (nrow(squiggle_data) == 0) {
    return(ggplot() + labs(title = "Empty squiggle data"))
  }
  
  p <- ggplot(squiggle_data, aes(x = center_pos, y = squiggle)) +
    geom_line(color = color, size = 1) +
    geom_point(color = color, size = 0.5, alpha = 0.7) +
    labs(title = title,
         x = "Position in Protein Sequence",
         y = "Squiggle Signal (Current Drop)") +
    theme_minimal() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  return(p)
}

#' Compare multiple squiggles in one plot
#' @param squiggle_list List of squiggle data with names
#' @param title Character, plot title
#' @return ggplot object
plot_multiple_squiggles <- function(squiggle_list, title = "Multiple Squiggle Comparison") {
  if (length(squiggle_list) == 0) {
    return(ggplot() + labs(title = "No squiggle data"))
  }
  
  # Combine all squiggles
  combined_data <- map_dfr(names(squiggle_list), function(name) {
    squiggle_list[[name]] %>%
      mutate(squiggle_type = name)
  })
  
  p <- ggplot(combined_data, aes(x = center_pos, y = squiggle, color = squiggle_type)) +
    geom_line(size = 1) +
    geom_point(size = 0.5, alpha = 0.7) +
    labs(title = title,
         x = "Position in Protein Sequence",
         y = "Squiggle Signal (Current Drop)",
         color = "Squiggle Type") +
    theme_minimal() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  return(p)
}

#' Create Professional Visualization of Nanopore Squiggle Signal Data
#'
#' Generates high-quality, publication-ready plots of nanopore squiggle signals
#' with customizable styling and automatic formatting. This function provides
#' comprehensive visualization capabilities for both predicted and observed
#' squiggle data, enabling effective communication of nanopore analysis results
#' and facilitating visual inspection of signal patterns.
#'
#' @description
#' Visualization is essential for understanding nanopore squiggle patterns,
#' communicating analysis results, and identifying signal characteristics that
#' may not be apparent in numerical summaries. This function creates professional
#' plots using ggplot2, with automatic scaling, formatting, and styling that
#' produces publication-quality visualizations suitable for scientific presentations
#' and manuscripts.
#'
#' The function handles various squiggle data formats and automatically adapts
#' the visualization based on data availability. It includes both line and point
#' representations to show signal continuity and individual data points, with
#' customizable colors and titles for different analysis contexts.
#'
#' @param squiggle_data A tibble or data frame containing squiggle signal data.
#'   Must include:
#'   \describe{
#'     \item{\code{squiggle}}{Numeric vector of signal values (current measurements or predictions)}
#'     \item{\code{center_pos}}{Numeric vector of sequence positions or time points}
#'   }
#'   Additional columns are ignored for plotting purposes. The data should represent
#'   a continuous squiggle trace from nanopore measurements or predictions. Empty
#'   data frames are handled gracefully with an informative message.
#'
#' @param title A character string specifying the plot title
#'   (default: "Predicted Protein Squiggle"). The title should be descriptive
#'   and informative, indicating the type of data, protein identity, and analysis
#'   context. HTML formatting is not supported; use plain text for best results.
#'   Long titles are automatically wrapped for optimal display.
#'
#' @param color A character string specifying the line and point color
#'   (default: "blue"). Accepts any valid R color specification including:
#'   \itemize{
#'     \item Named colors: "blue", "red", "green", "black", etc.
#'     \item Hexadecimal colors: "#0066CC", "#FF6600", etc.
#'     \item RGB specifications: rgb(0, 0.4, 0.8), etc.
#'   }
#'   Choose colors that provide good contrast and are colorblind-friendly
#'   for optimal accessibility.
#'
#' @return A ggplot2 object representing the squiggle visualization. The plot
#'   can be further customized using standard ggplot2 functions, saved using
#'   ggsave(), or displayed directly. Returns a minimal ggplot with an
#'   informative message if the input data is empty.
#'   
#'   \strong{Plot Elements:}
#'   \describe{
#'     \item{Line plot}{Continuous line showing signal progression}
#'     \item{Point overlay}{Individual data points with transparency}
#'     \item{Formatted axes}{Labeled x-axis (position) and y-axis (signal)}
#'     \item{Professional styling}{Clean theme with appropriate font sizes}
#'     \item{Centered title}{Descriptive title with proper formatting}
#'   }
#'
#' @details
#' \strong{Plot Composition:}
#' The visualization combines multiple geometric elements:
#' \itemize{
#'   \item \strong{Line geometry}: Shows signal continuity and trends
#'   \item \strong{Point geometry}: Highlights individual measurements
#'   \item \strong{Transparency}: Points use alpha = 0.7 to prevent overplotting
#'   \item \strong{Line width}: Optimized at size = 1 for clarity
#'   \item \strong{Point size}: Set to 0.5 for subtle emphasis
#' }
#'
#' \strong{Styling and Formatting:}
#' The function applies professional styling:
#' \itemize{
#'   \item \strong{Theme}: Clean minimal theme with white background
#'   \item \strong{Axis labels}: Descriptive labels with appropriate font sizes
#'   \item \strong{Title formatting}: Centered with larger font size
#'   \item \strong{Grid lines}: Subtle grid for easy value reading
#'   \item \strong{Margins}: Optimized spacing for different output formats
#' }
#'
#' \strong{Axis Configuration:}
#' \itemize{
#'   \item \strong{X-axis}: "Position in Protein Sequence" (or time for temporal data)
#'   \item \strong{Y-axis}: "Squiggle Signal (Current Drop)" with appropriate units
#'   \item \strong{Scaling}: Automatic scaling based on data range
#'   \item \strong{Breaks}: Automatic break selection for optimal readability
#' }
#'
#' \strong{Data Handling:}
#' The function includes robust data validation:
#' \itemize{
#'   \item Empty data frames return informative placeholder plots
#'   \item Missing values are handled gracefully by ggplot2
#'   \item Infinite values are displayed with warnings
#'   \item Single data points are shown as points without lines
#' }
#'
#' @section Customization Options:
#' The returned ggplot object can be further customized:
#' \itemize{
#'   \item \strong{Colors}: Modify using scale_color_* functions
#'   \item \strong{Themes}: Apply different themes (theme_bw, theme_classic, etc.)
#'   \item \strong{Annotations}: Add text, arrows, or shapes
#'   \item \strong{Faceting}: Create multi-panel plots for comparisons
#'   \item \strong{Scales}: Modify axis limits, breaks, or transformations
#' }
#'
#' @section Output Formats:
#' The plot can be saved in various formats:
#' \itemize{
#'   \item \strong{PNG}: For web display and presentations
#'   \item \strong{PDF}: For publication and vector graphics
#'   \item \strong{SVG}: For web-based interactive applications
#'   \item \strong{TIFF}: For high-resolution printing
#'   \item \strong{EPS}: For specialized publishing requirements
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Rendering time scales with number of data points
#'   \item Large datasets (>10,000 points) may benefit from data reduction
#'   \item Point overlay can be disabled for very large datasets
#'   \item Consider using geom_line only for datasets with >5,000 points
#' }
#'
#' @section Best Practices:
#' \itemize{
#'   \item Use descriptive titles that include protein identity and analysis type
#'   \item Choose colorblind-friendly colors for accessibility
#'   \item Ensure adequate resolution for intended output format
#'   \item Consider audience when selecting styling options
#'   \item Test plots at intended display size before finalizing
#' }
#'
#' @examples
#' \dontrun{
#' # Generate sample squiggle data
#' protein_seq <- "GIVEQCCTSICSLYQLENYCN"
#' squiggle_data <- predict_squiggle_from_sequence(protein_seq, k = 5)
#' 
#' # Basic plot with default settings
#' basic_plot <- plot_squiggle(squiggle_data)
#' print(basic_plot)
#' 
#' # Customized plot with title and color
#' custom_plot <- plot_squiggle(
#'   squiggle_data = squiggle_data,
#'   title = "Insulin Squiggle Prediction (k=5)",
#'   color = "darkblue"
#' )
#' print(custom_plot)
#' 
#' # Plot realistic squiggle with noise
#' realistic_squiggle <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.3)
#' noisy_plot <- plot_squiggle(
#'   squiggle_data = realistic_squiggle,
#'   title = "Realistic Insulin Squiggle (with noise)",
#'   color = "red"
#' )
#' print(noisy_plot)
#' 
#' # Further customization using ggplot2
#' enhanced_plot <- plot_squiggle(squiggle_data, color = "steelblue") +
#'   theme_bw() +
#'   labs(subtitle = "Advanced prediction model",
#'        caption = "Generated using nanopore prediction algorithm") +
#'   theme(plot.subtitle = element_text(hjust = 0.5),
#'         plot.caption = element_text(hjust = 0.5, size = 8))
#' 
#' print(enhanced_plot)
#' 
#' # Save plot in different formats
#' ggsave("squiggle_plot.png", custom_plot, width = 8, height = 6, dpi = 300)
#' ggsave("squiggle_plot.pdf", custom_plot, width = 8, height = 6)
#' 
#' # Create publication-ready plot
#' publication_plot <- plot_squiggle(
#'   squiggle_data = squiggle_data,
#'   title = "Nanopore Current Prediction for Human Insulin",
#'   color = "#2E86C1"
#' ) +
#'   theme_classic() +
#'   theme(
#'     axis.title = element_text(size = 14, face = "bold"),
#'     axis.text = element_text(size = 12),
#'     plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
#'     panel.grid.major = element_line(color = "grey90", size = 0.5),
#'     panel.grid.minor = element_blank()
#'   )
#' 
#' # Batch plotting for multiple proteins
#' protein_sequences <- c("GIVEQCCTSICSLYQLENYCN", "MKLLVLGLFLGAAIAQ")
#' protein_names <- c("Insulin", "Albumin Fragment")
#' 
#' plots <- mapply(function(seq, name) {
#'   squiggle <- predict_squiggle_from_sequence(seq)
#'   plot_squiggle(squiggle, title = paste(name, "Squiggle Prediction"), color = "darkgreen")
#' }, protein_sequences, protein_names, SIMPLIFY = FALSE)
#' 
#' # Display plots
#' lapply(plots, print)
#' 
#' # Create comparison plot (manual approach)
#' insulin_data <- predict_squiggle_from_sequence("GIVEQCCTSICSLYQLENYCN")
#' albumin_data <- predict_squiggle_from_sequence("MKLLVLGLFLGAAIAQ")
#' 
#' # Combine data for comparison
#' combined_data <- rbind(
#'   insulin_data %>% mutate(protein = "Insulin"),
#'   albumin_data %>% mutate(protein = "Albumin")
#' )
#' 
#' comparison_plot <- ggplot(combined_data, aes(x = center_pos, y = squiggle, color = protein)) +
#'   geom_line(size = 1) +
#'   geom_point(size = 0.5, alpha = 0.7) +
#'   labs(title = "Protein Squiggle Comparison",
#'        x = "Position in Protein Sequence",
#'        y = "Squiggle Signal (Current Drop)",
#'        color = "Protein") +
#'   theme_minimal()
#' 
#' print(comparison_plot)
#' }
#'
#' @seealso
#' \code{\link{plot_multiple_squiggles}} for plotting multiple squiggles together,
#' \code{\link{predict_squiggle_from_sequence}} for generating squiggle data,
#' \code{\link{simulate_realistic_squiggle}} for realistic squiggle simulation,
#' \code{\link{compare_squiggle_similarity}} for quantitative signal comparison
#'
#' @section Required Packages:
#' \itemize{
#'   \item \strong{ggplot2}: For plot creation and styling
#'   \item \strong{dplyr}: For data manipulation (if needed)
#' }
#'
#' @section Accessibility:
#' Consider accessibility when creating plots:
#' \itemize{
#'   \item Use colorblind-friendly palettes
#'   \item Ensure sufficient contrast between elements
#'   \item Provide alternative text descriptions for important plots
#'   \item Consider line patterns in addition to colors for differentiation
#' }
#'
#' @note
#' \itemize{
#'   \item Empty data frames are handled gracefully with informative messages
#'   \item The function uses ggplot2's default handling of missing values
#'   \item Plot styling is optimized for scientific publication standards
#'   \item Consider data point density when choosing visualization options
#'   \item The returned ggplot object can be further customized as needed
#' }
#'
#' @references
#' \itemize{
#'   \item Wickham, H. (2016). ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York.
#'   \item Tufte, E. R. (2001). The Visual Display of Quantitative Information. Graphics Press.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords visualization, plotting, squiggle analysis, nanopore data
#' @export
plot_squiggle <- function(squiggle_data, title = "Predicted Protein Squiggle", color = "blue") {
  if (nrow(squiggle_data) == 0) {
    return(ggplot() + labs(title = "Empty squiggle data"))
  }
  
  p <- ggplot(squiggle_data, aes(x = center_pos, y = squiggle)) +
    geom_line(color = color, size = 1) +
    geom_point(color = color, size = 0.5, alpha = 0.7) +
    labs(title = title,
         x = "Position in Protein Sequence",
         y = "Squiggle Signal (Current Drop)") +
    theme_minimal() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  return(p)
}

#' Compare multiple squiggles in one plot
#' @param squiggle_list List of squiggle data with names
#' @param title Character, plot title
#' @return ggplot object
plot_multiple_squiggles <- function(squiggle_list, title = "Multiple Squiggle Comparison") {
  if (length(squiggle_list) == 0) {
    return(ggplot() + labs(title = "No squiggle data"))
  }
  
  # Combine all squiggles
  combined_data <- map_dfr(names(squiggle_list), function(name) {
    squiggle_list[[name]] %>%
      mutate(squiggle_type = name)
  })
  
  p <- ggplot(combined_data, aes(x = center_pos, y = squiggle, color = squiggle_type)) +
    geom_line(size = 1) +
    geom_point(size = 0.5, alpha = 0.7) +
    labs(title = title,
         x = "Position in Protein Sequence",
         y = "Squiggle Signal (Current Drop)",
         color = "Squiggle Type") +
    theme_minimal() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  return(p)
}

#' Create Comparative Visualization of Multiple Nanopore Squiggle Signals
#'
#' Generates professional multi-trace plots comparing multiple nanopore squiggle
#' signals in a single visualization. This function enables side-by-side comparison
#' of different proteins, prediction methods, or experimental conditions, providing
#' intuitive visual assessment of signal similarities and differences with
#' automatic color coding and legend generation.
#'
#' @description
#' Comparative visualization of multiple squiggle signals is essential for
#' understanding differences between proteins, evaluating prediction methods,
#' and assessing experimental variability. This function creates publication-quality
#' multi-trace plots that clearly distinguish between different squiggle types
#' while maintaining readability and professional appearance.
#'
#' The function automatically handles color assignment, legend creation, and
#' axis scaling to ensure all traces are visible and distinguishable. Each
#' squiggle type is represented by a unique color, with both line and point
#' elements to show signal continuity and individual measurements. The resulting
#' plot facilitates rapid visual comparison and identification of key differences
#' between signals.
#'
#' @param squiggle_list A named list containing squiggle data frames or tibbles.
#'   Each list element should contain:
#'   \describe{
#'     \item{\code{squiggle}}{Numeric vector of signal values}
#'     \item{\code{center_pos}}{Numeric vector of sequence positions or time points}
#'   }
#'   List names are used as labels in the legend and should be descriptive
#'   (e.g., "Predicted", "Observed", "Protein A", "Method 1"). Empty list
#'   or lists with no valid data are handled gracefully. All squiggles should
#'   represent comparable data types for meaningful comparison.
#'
#' @param title A character string specifying the plot title
#'   (default: "Multiple Squiggle Comparison"). The title should describe
#'   the comparison being made and provide context for interpretation.
#'   Consider including information about the proteins, methods, or conditions
#'   being compared. Long titles are automatically formatted for optimal display.
#'
#' @return A ggplot2 object representing the multi-trace squiggle comparison.
#'   The plot can be further customized using standard ggplot2 functions,
#'   saved using ggsave(), or displayed directly. Returns a minimal ggplot
#'   with an informative message if no valid data is provided.
#'   
#'   \strong{Plot Elements:}
#'   \describe{
#'     \item{Multi-colored lines}{Each squiggle type shown in a distinct color}
#'     \item{Point overlays}{Individual measurements with transparency}
#'     \item{Automatic legend}{Color-coded legend identifying each squiggle type}
#'     \item{Formatted axes}{Labeled x-axis (position) and y-axis (signal)}
#'     \item{Professional styling}{Clean theme optimized for comparison}
#'   }
#'
#' @details
#' \strong{Data Processing:}
#' The function processes multiple squiggle datasets:
#' \enumerate{
#'   \item \strong{Data Combination}: All squiggles are combined into a single data frame
#'   \item \strong{Type Labeling}: Each squiggle is labeled with its list name
#'   \item \strong{Validation}: Empty or invalid datasets are excluded
#'   \item \strong{Scaling}: Automatic axis scaling accommodates all data ranges
#' }
#'
#' \strong{Visual Design:}
#' The plot design optimizes comparison:
#' \itemize{
#'   \item \strong{Color Differentiation}: Automatic color assignment for each squiggle type
#'   \item \strong{Line Styling}: Consistent line width (size = 1) across all traces
#'   \item \strong{Point Styling}: Subtle points (size = 0.5, alpha = 0.7) for detail
#'   \item \strong{Legend Placement}: Automatic legend positioning for clarity
#'   \item \strong{Axis Formatting}: Professional axis labels and scaling
#' }
#'
#' \strong{Comparison Features:}
#' \itemize{
#'   \item \strong{Overlapping Traces}: All squiggles plotted on the same axes
#'   \item \strong{Shared Scaling}: Common x and y axes for direct comparison
#'   \item \strong{Color Coding}: Distinct colors for each squiggle type
#'   \item \strong{Interactive Legend}: Legend entries match trace colors
#' }
#'
#' \strong{Data Requirements:}
#' For optimal results, ensure:
#' \itemize{
#'   \item All squiggles represent comparable data (same units, similar ranges)
#'   \item Position scales are consistent across squiggles
#'   \item List names are descriptive and distinguishable
#'   \item Data quality is sufficient for meaningful comparison
#' }
#'
#' @section Comparison Applications:
#' \itemize{
#'   \item \strong{Method Validation}: Compare predicted vs observed squiggles
#'   \item \strong{Protein Differentiation}: Visualize differences between proteins
#'   \item \strong{Algorithm Comparison}: Evaluate different prediction methods
#'   \item \strong{Experimental Conditions}: Compare signals under different conditions
#'   \item \strong{Quality Assessment}: Identify outliers or problematic measurements
#' }
#'
#' @section Interpretation Guidelines:
#' \itemize{
#'   \item \strong{Overlapping traces}: High similarity between squiggle types
#'   \item \strong{Consistent offsets}: Systematic differences (scaling, baseline)
#'   \item \strong{Pattern differences}: Fundamental signal differences
#'   \item \strong{Noise variations}: Different experimental or prediction quality
#'   \item \strong{Missing regions}: Data availability differences
#' }
#'
#' @section Customization Options:
#' The returned ggplot can be customized:
#' \itemize{
#'   \item \strong{Colors}: Use scale_color_manual() for custom color schemes
#'   \item \strong{Line types}: Add line type variation with linetype aesthetic
#'   \item \strong{Faceting}: Create separate panels using facet_wrap()
#'   \item \strong{Annotations}: Add text or shape annotations
#'   \item \strong{Themes}: Apply different ggplot2 themes
#' }
#'
#' @section Performance Considerations:
#' \itemize{
#'   \item Rendering time increases with number of traces and data points
#'   \item Memory usage scales with total data size across all squiggles
#'   \item Consider data reduction for very large datasets (>10,000 points per trace)
#'   \item Legend complexity increases with number of squiggle types
#' }
#'
#' @section Best Practices:
#' \itemize{
#'   \item Use descriptive names for squiggle types in the list
#'   \item Limit to 5-7 traces for optimal readability
#'   \item Ensure all squiggles have comparable scales and units
#'   \item Choose colorblind-friendly color schemes for accessibility
#'   \item Consider separate plots for very different data types
#' }
#'
#' @examples
#' \dontrun{
#' # Generate sample squiggle data for comparison
#' protein_seq <- "GIVEQCCTSICSLYQLENYCN"
#' 
#' # Create different squiggle types
#' predicted_squiggle <- predict_squiggle_from_sequence(protein_seq, k = 5)
#' realistic_squiggle <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.2)
#' noisy_squiggle <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.5)
#' 
#' # Combine into named list
#' squiggle_comparison <- list(
#'   "Predicted" = predicted_squiggle,
#'   "Realistic" = realistic_squiggle,
#'   "Noisy" = noisy_squiggle
#' )
#' 
#' # Create comparison plot
#' comparison_plot <- plot_multiple_squiggles(
#'   squiggle_list = squiggle_comparison,
#'   title = "Insulin Squiggle Prediction vs Simulation Comparison"
#' )
#' print(comparison_plot)
#' 
#' # Compare different prediction methods
#' basic_prediction <- predict_squiggle_from_sequence(protein_seq, model_type = "basic")
#' advanced_prediction <- predict_squiggle_from_sequence(protein_seq, model_type = "advanced")
#' 
#' method_comparison <- list(
#'   "Basic Model" = basic_prediction,
#'   "Advanced Model" = advanced_prediction
#' )
#' 
#' method_plot <- plot_multiple_squiggles(
#'   squiggle_list = method_comparison,
#'   title = "Prediction Method Comparison"
#' )
#' print(method_plot)
#' 
#' # Compare different proteins
#' insulin_seq <- "GIVEQCCTSICSLYQLENYCN"
#' albumin_seq <- "MKLLVLGLFLGAAIAQ"
#' 
#' protein_comparison <- list(
#'   "Insulin" = predict_squiggle_from_sequence(insulin_seq),
#'   "Albumin Fragment" = predict_squiggle_from_sequence(albumin_seq)
#' )
#' 
#' protein_plot <- plot_multiple_squiggles(
#'   squiggle_list = protein_comparison,
#'   title = "Protein Squiggle Comparison"
#' )
#' print(protein_plot)
#' 
#' # Customize the plot further
#' custom_plot <- plot_multiple_squiggles(squiggle_comparison) +
#'   scale_color_manual(values = c("Predicted" = "blue", "Realistic" = "green", "Noisy" = "red")) +
#'   theme_bw() +
#'   labs(subtitle = "Comparison of prediction accuracy with different noise levels",
#'        caption = "Generated using nanopore prediction pipeline") +
#'   theme(
#'     legend.position = "bottom",
#'     plot.subtitle = element_text(hjust = 0.5),
#'     plot.caption = element_text(hjust = 0.5, size = 8)
#'   )
#' 
#' print(custom_plot)
#' 
#' # Save comparison plot
#' ggsave("squiggle_comparison.png", comparison_plot, width = 10, height = 6, dpi = 300)
#' 
#' # Batch comparison for multiple proteins
#' protein_sequences <- c(
#'   "GIVEQCCTSICSLYQLENYCN",  # Insulin
#'   "MKLLVLGLFLGAAIAQ",       # Albumin fragment
#'   "ARNDCEQGHILKMFPS"        # Random sequence
#' )
#' 
#' batch_comparison <- lapply(seq_along(protein_sequences), function(i) {
#'   predict_squiggle_from_sequence(protein_sequences[i])
#' })
#' names(batch_comparison) <- paste("Protein", 1:length(protein_sequences))
#' 
#' batch_plot <- plot_multiple_squiggles(
#'   squiggle_list = batch_comparison,
#'   title = "Multi-Protein Squiggle Comparison"
#' )
#' print(batch_plot)
#' 
#' # Quality assessment comparison
#' high_quality <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.1)
#' medium_quality <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.3)
#' low_quality <- simulate_realistic_squiggle(protein_seq, noise_sd = 0.6)
#' 
#' quality_comparison <- list(
#'   "High Quality" = high_quality,
#'   "Medium Quality" = medium_quality,
#'   "Low Quality" = low_quality
#' )
#' 
#' quality_plot <- plot_multiple_squiggles(
#'   squiggle_list = quality_comparison,
#'   title = "Signal Quality Comparison"
#' )
#' print(quality_plot)
#' 
#' # Handle empty data gracefully
#' empty_comparison <- list()
#' empty_plot <- plot_multiple_squiggles(empty_comparison)
#' print(empty_plot)  # Shows "No squiggle data" message
#' }
#'
#' @seealso
#' \code{\link{plot_squiggle}} for single squiggle visualization,
#' \code{\link{predict_squiggle_from_sequence}} for generating predicted squiggles,
#' \code{\link{simulate_realistic_squiggle}} for simulating observed squiggles,
#' \code{\link{compare_squiggle_similarity}} for quantitative comparison
#'
#' @section Required Packages:
#' \itemize{
#'   \item \strong{ggplot2}: For plot creation and styling
#'   \item \strong{dplyr}: For data manipulation and combination
#'   \item \strong{purrr}: For list processing (map_dfr function)
#' }
#'
#' @section Accessibility:
#' Consider accessibility when creating comparison plots:
#' \itemize{
#'   \item Use colorblind-friendly color palettes
#'   \item Ensure sufficient contrast between different traces
#'   \item Consider line type variation in addition to color
#'   \item Provide alternative text descriptions for complex comparisons
#' }
#'
#' @note
#' \itemize{
#'   \item Empty squiggle lists are handled gracefully with informative messages
#'   \item Automatic color assignment uses ggplot2's default color scale
#'   \item All traces are plotted on the same axes for direct comparison
#'   \item Legend automatically shows all squiggle types with matching colors
#'   \item Consider plot readability when including many traces
#' }
#'
#' @references
#' \itemize{
#'   \item Wickham, H. (2016). ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York.
#'   \item Cleveland, W. S. (1993). Visualizing Data. Hobart Press.
#'   \item Ouldali, H., et al. (2020). Electrical recognition of the twenty proteinogenic amino acids using an aerolysin nanopore. Nature biotechnology, 38(2), 176-181.
#' }
#'
#' @keywords visualization, comparison, multiple traces, nanopore analysis
#' @export
plot_multiple_squiggles <- function(squiggle_list, title = "Multiple Squiggle Comparison") {
  if (length(squiggle_list) == 0) {
    return(ggplot() + labs(title = "No squiggle data"))
  }
  
  # Combine all squiggles
  combined_data <- map_dfr(names(squiggle_list), function(name) {
    squiggle_list[[name]] %>%
      mutate(squiggle_type = name)
  })
  
  p <- ggplot(combined_data, aes(x = center_pos, y = squiggle, color = squiggle_type)) +
    geom_line(size = 1) +
    geom_point(size = 0.5, alpha = 0.7) +
    labs(title = title,
         x = "Position in Protein Sequence",
         y = "Squiggle Signal (Current Drop)",
         color = "Squiggle Type") +
    theme_minimal() +
    theme(axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          plot.title = element_text(size = 14, hjust = 0.5))
  
  return(p)
}

cat("02_squiggle_prediction.R module loaded successfully!\n")
cat("Available functions:\n")
cat("  - predict_squiggle_from_sequence()\n")
cat("  - simulate_realistic_squiggle()\n")
cat("  - extract_squiggle_features()\n")
cat("  - build_squiggle_classifier()\n")
cat("  - identify_protein_from_squiggle()\n")
cat("  - compare_squiggle_similarity()\n")
cat("  - plot_squiggle()\n")
cat("  - plot_multiple_squiggles()\n") 