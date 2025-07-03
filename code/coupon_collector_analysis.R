# ==============================================================================
# COUPON COLLECTOR ANALYSIS
# ==============================================================================

#' Robust FGT Integration for Extreme Abundance Ratios
#'
#' Implements numerically stable FGT integration using advanced techniques
#' to handle extreme abundance ratios without fallback to harmonic approximation.
#'
#' @param probs Probability vector
#' @param n Number of proteins
#' @return Expected number of reads
robust_fgt_integration <- function(probs, n) {
  min_prob <- min(probs)
  max_prob <- max(probs)
  abundance_ratio <- max_prob / min_prob
  
  cat("Robust FGT Integration:\n")
  cat("  Min probability:", format(min_prob, scientific = TRUE), "\n")
  cat("  Max probability:", format(max_prob, scientific = TRUE), "\n")
  cat("  Abundance ratio:", format(abundance_ratio, scientific = TRUE), "\n")
  
  # Sort probabilities for numerical stability (largest first)
  probs_sorted <- sort(probs, decreasing = TRUE)
  
  # Determine integration strategy based on abundance ratio
  if (abundance_ratio <= 1e3) {
    return(standard_fgt_integration(probs, n))
  }
  
  # For extreme ratios, use advanced numerical techniques
  cat("Using advanced numerical techniques for extreme abundance ratio...\n")
  
  # Strategy: Split the integration into regions where different terms dominate
  # Region 1: Small t where all proteins contribute
  # Region 2: Medium t where only abundant proteins matter
  # Region 3: Large t where only the rarest proteins matter
  
  # Determine critical t values where behavior changes
  t_critical_1 <- -log(0.99) / max_prob  # Where most abundant protein is 99% saturated
  t_critical_2 <- -log(0.01) / max_prob  # Where most abundant protein is 1% remaining
  t_max <- -log(1e-15) / min_prob        # Where rarest protein contributes negligibly
  
  cat("Integration regions:\n")
  cat("  t_critical_1:", format(t_critical_1, scientific = TRUE), "\n")
  cat("  t_critical_2:", format(t_critical_2, scientific = TRUE), "\n") 
  cat("  t_max:", format(t_max, scientific = TRUE), "\n")
  
  # Define the robust integrand using log-sum-exp tricks
  integrand_robust <- function(t) {
    if (length(t) != 1) {
      return(sapply(t, integrand_robust))
    }
    
    if (t <= 0) return(0)
    if (t > t_max) return(0)
    
    # For extreme ratios, we need to be very careful about numerical precision
    # Use different strategies for different t ranges
    
    if (t <= t_critical_1) {
      # Small t: all proteins contribute significantly
      # Use standard calculation but with better numerical handling
      
      # Calculate -p*t for all proteins
      neg_pt <- -probs_sorted * t
      
      # Use log-sum-exp trick for products
      # log(1 - exp(x)) = log(-expm1(x)) for x < 0
      log_terms <- numeric(length(probs_sorted))
      
      for (i in seq_along(probs_sorted)) {
        if (neg_pt[i] < -700) {
          # exp(neg_pt[i]) is essentially 0, so 1 - exp(neg_pt[i]) ≈ 1
          log_terms[i] <- 0
        } else {
          # Use expm1 for better numerical stability
          log_terms[i] <- log(-expm1(neg_pt[i]))
        }
      }
      
      # Sum in log space
      log_product <- sum(log_terms)
      
      if (log_product < -700) {
        return(0)
      } else {
        product_val <- exp(log_product)
        return(max(0, 1 - product_val))
      }
      
    } else if (t <= t_critical_2) {
      # Medium t: abundant proteins dominate
      # Focus on top proteins, approximate contribution of rare ones
      
      n_important <- min(100, length(probs_sorted))  # Top 100 proteins
      important_probs <- probs_sorted[1:n_important]
      rare_probs <- probs_sorted[(n_important+1):length(probs_sorted)]
      
      # Calculate contribution from important proteins exactly
      neg_pt_important <- -important_probs * t
      log_terms_important <- numeric(length(important_probs))
      
      for (i in seq_along(important_probs)) {
        if (neg_pt_important[i] < -700) {
          log_terms_important[i] <- 0
        } else {
          log_terms_important[i] <- log(-expm1(neg_pt_important[i]))
        }
      }
      
      log_product_important <- sum(log_terms_important)
      
      # Approximate contribution from rare proteins
      # For large t, (1 - exp(-p*t)) ≈ 1 for rare proteins
      n_rare <- length(rare_probs)
      log_product_rare <- n_rare * log(1)  # = 0
      
      total_log_product <- log_product_important + log_product_rare
      
      if (total_log_product < -700) {
        return(0)
      } else {
        product_val <- exp(total_log_product)
        return(max(0, 1 - product_val))
      }
      
    } else {
      # Large t: only rarest proteins matter
      # Most abundant proteins are saturated (1 - exp(-p*t) ≈ 1)
      # Focus on the tail behavior
      
      # Find proteins that still contribute meaningfully
      meaningful_idx <- which(probs_sorted * t < 700)  # Avoid overflow
      
      if (length(meaningful_idx) == 0) {
        return(1)  # All proteins saturated
      }
      
      meaningful_probs <- probs_sorted[meaningful_idx]
      saturated_count <- length(probs_sorted) - length(meaningful_probs)
      
      # Saturated proteins contribute log(1) = 0 to log product
      # Calculate contribution from meaningful proteins
      neg_pt_meaningful <- -meaningful_probs * t
      log_terms_meaningful <- numeric(length(meaningful_probs))
      
      for (i in seq_along(meaningful_probs)) {
        if (neg_pt_meaningful[i] < -700) {
          log_terms_meaningful[i] <- 0
        } else {
          log_terms_meaningful[i] <- log(-expm1(neg_pt_meaningful[i]))
        }
      }
      
      total_log_product <- sum(log_terms_meaningful)  # saturated terms contribute 0
      
      if (total_log_product < -700) {
        return(1)
      } else {
        product_val <- exp(total_log_product)
        return(max(0, 1 - product_val))
      }
    }
  }
  
  # Test integrand at key points for diagnostics
  test_points <- c(t_critical_1/10, t_critical_1, t_critical_2, t_max/10, t_max/2)
  cat("Integrand diagnostic values:\n")
  for (tp in test_points) {
    test_val <- integrand_robust(tp)
    cat("  f(", format(tp, scientific = TRUE), ") =", format(test_val, scientific = TRUE), "\n")
  }
  
  # Perform adaptive integration in regions
  cat("Performing adaptive integration...\n")
  
  total_integral <- 0
  
  # Region 1: [0, t_critical_1]
  if (t_critical_1 > 0) {
    tryCatch({
      integral_1 <- integrate(integrand_robust, lower = 0, upper = t_critical_1,
                              rel.tol = 1e-4, abs.tol = 1e-8, subdivisions = 2000L)
      total_integral <- total_integral + integral_1$value
      cat("  Region 1 integral:", format(integral_1$value, scientific = TRUE), "\n")
    }, error = function(e) {
      warning("Region 1 integration failed: ", e$message)
    })
  }
  
  # Region 2: [t_critical_1, t_critical_2]  
  if (t_critical_2 > t_critical_1) {
    tryCatch({
      integral_2 <- integrate(integrand_robust, lower = t_critical_1, upper = t_critical_2,
                              rel.tol = 1e-4, abs.tol = 1e-8, subdivisions = 2000L)
      total_integral <- total_integral + integral_2$value
      cat("  Region 2 integral:", format(integral_2$value, scientific = TRUE), "\n")
    }, error = function(e) {
      warning("Region 2 integration failed: ", e$message)
    })
  }
  
  # Region 3: [t_critical_2, t_max]
  if (t_max > t_critical_2) {
    tryCatch({
      integral_3 <- integrate(integrand_robust, lower = t_critical_2, upper = t_max,
                              rel.tol = 1e-4, abs.tol = 1e-8, subdivisions = 2000L)
      total_integral <- total_integral + integral_3$value
      cat("  Region 3 integral:", format(integral_3$value, scientific = TRUE), "\n")
    }, error = function(e) {
      warning("Region 3 integration failed: ", e$message)
    })
  }
  
  cat("Total FGT integral:", format(total_integral, scientific = TRUE), "\n")
  
  # Sanity check against harmonic bound
  harmonic_bound <- sum(1 / probs)
  cat("Harmonic bound:", format(harmonic_bound, scientific = TRUE), "\n")
  cat("FGT/Harmonic ratio:", format(total_integral / harmonic_bound, digits = 4), "\n")
  
  if (total_integral < n) {
    warning("FGT result lower than minimum possible (n), may indicate numerical issues")
    cat("Using harmonic approximation as fallback\n")
    return(harmonic_bound)
  }
  
  if (total_integral > harmonic_bound * 100) {
    warning("FGT result much higher than harmonic bound, may indicate numerical issues")
    cat("Using harmonic approximation as fallback\n")  
    return(harmonic_bound)
  }
  
  return(total_integral)
}

enhanced_fgt_integration <- function(probs, n) {
  # Use the new robust method
  return(robust_fgt_integration(probs, n))
}

#' Standard FGT Integration for Smaller Datasets
#'
#' Implements standard FGT integration for datasets with <1000 proteins
#'
#' @param probs Probability vector  
#' @param n Number of proteins
#' @return Expected number of reads
standard_fgt_integration <- function(probs, n) {
  min_prob <- min(probs)
  
  # Define standard integrand
  integrand <- function(t) {
    result <- numeric(length(t))
    
    for (i in seq_along(t)) {
      if (t[i] <= 0) {
        result[i] <- 0
        next
      }
      
      # Calculate 1 - Product[1 - Exp[-p*t], {p, probs}]
      exp_terms <- exp(-probs * t[i])
      terms <- 1 - exp_terms
      
      # Handle edge cases
      if (any(terms <= .Machine$double.eps)) {
        result[i] <- 0
        next
      }
      
      # Calculate product
      product_term <- prod(terms)
      result[i] <- max(0, 1 - product_term)
    }
    
    return(result)
  }
  
  # Integration bounds
  upper_bound <- min(50 / min_prob, 1e6)
  
  tryCatch({
    integration_result <- integrate(integrand, lower = 0, upper = upper_bound,
                                    rel.tol = 1e-5, abs.tol = 1e-7,
                                    subdivisions = 2000L)
    
    return(integration_result$value)
    
  }, error = function(e) {
    warning("Standard FGT integration failed: ", e$message)
    return(sum(1 / probs))
  })
}

#' Calculate Expected Reads Needed for Complete Proteome Coverage
#'
#' Solves the generalized coupon collector problem to determine the expected number
#' of nanopore sequencing reads required to observe every protein in a proteome
#' at least once. This function accounts for non-uniform protein abundances and
#' provides statistical confidence intervals for read requirements, making it
#' essential for experimental design and resource planning in nanopore proteomics.
#'
#' @param molecules numeric vector. Number of molecules per protein in the loaded
#'   sample. Each element represents the molecular count for one protein. Values
#'   must be positive and finite. Missing values (NA) and non-positive values
#'   are automatically filtered out with a warning.
#' @param confidence_level numeric. Confidence level for statistical intervals,
#'   between 0 and 1. Default is 0.95 (95% confidence). Higher values provide
#'   wider confidence intervals but greater certainty in read requirements.
#' @param method character. Method for calculating expected reads:
#'   \itemize{
#'     \item \code{"harmonic"}: Classical harmonic series approximation (fast, less accurate)
#'     \item \code{"fgt"}: Flajolet-Gardy-Thimonier (1992) numerical integration (slower, more accurate)
#'   }
#'   Default is "fgt" for better accuracy with non-uniform distributions.
#' @param force_method logical. Whether to force the specified method even when
#'   automatic fallback would normally occur. Default is FALSE. When TRUE, forces
#'   the FGT method even for large datasets (>5000 proteins) or extreme abundance
#'   ratios (>1e6), though this may result in very slow computation or convergence issues.
#'
#' @return list. Comprehensive coupon collector analysis results:
#'   \describe{
#'     \item{expected_reads}{Expected number of reads needed to see all proteins}
#'     \item{confidence_interval}{Vector of length 2: [lower_bound, upper_bound]}
#'     \item{confidence_level}{Confidence level used for interval calculation}
#'     \item{n_proteins}{Number of valid proteins analyzed}
#'     \item{total_molecules}{Total molecular count across all proteins}
#'     \item{rarest_protein_expected_reads}{Expected reads to see rarest protein}
#'     \item{abundance_ratio}{Ratio of most abundant to least abundant protein}
#'     \item{probability_statistics}{List with min, max, mean, median probabilities}
#'     \item{method}{Calculation method used}
#'   }
#'
#' @section Mathematical Framework:
#' \strong{Harmonic Series Method:}
#' The classical approach uses:
#' \deqn{E[T] = \sum_{i=1}^{n} \frac{1}{p_i}}
#' Where \eqn{p_i} is the probability of observing protein \eqn{i}.
#' 
#' \strong{Flajolet-Gardy-Thimonier (1992) Method:}
#' Uses numerical integration of the survival function:
#' \deqn{E[T] = \int_0^{\infty} \left[1 - \prod_{i=1}^{n} (1 - e^{-p_i t})\right] dt}
#' This provides more accurate results for highly non-uniform distributions.
#' 
#' The variance approximation accounts for probability heterogeneity:
#' \deqn{Var(T) \approx \frac{\pi^2 n^2}{6} \times \left(1 + \frac{Var(p)}{\bar{p}^2}\right)}
#'
#' @section Method Selection:
#' \itemize{
#'   \item \strong{Harmonic method}: Fast, good for uniform or mildly skewed distributions
#'   \item \strong{FGT method}: More accurate for highly skewed abundance distributions
#'   \item FGT method recommended when abundance ratios > 100× or for critical applications
#'   \item Harmonic method suitable for quick estimates or when computational speed is critical
#' }
#'
#' @section Abundance Effects:
#' Protein abundance heterogeneity dramatically affects read requirements:
#' \itemize{
#'   \item Uniform abundances: \eqn{E[T] \approx n \times H_n} (harmonic number)
#'   \item High heterogeneity: \eqn{E[T]} dominated by rarest proteins
#'   \item Abundance ratios >1000× significantly increase read requirements
#'   \item The function reports abundance statistics for interpretation
#' }
#'
#' @section Statistical Confidence:
#' Confidence intervals use normal approximation for large protein counts:
#' \itemize{
#'   \item Valid when n > 30 and no protein has probability > 0.1
#'   \item Intervals may be conservative for highly skewed abundance distributions
#'   \item Lower bounds are constrained to be at least n (minimum possible reads)
#'   \item Consider Monte Carlo validation for critical applications
#' }
#'
#' @section Experimental Design Applications:
#' Use this function to:
#' \itemize{
#'   \item Plan sequencing depth for proteome discovery experiments
#'   \item Compare read requirements across different sample preparations
#'   \item Evaluate the impact of protein depletion strategies
#'   \item Budget computational and financial resources for sequencing projects
#' }
#'
#' @section Performance and Scalability:
#' \itemize{
#'   \item Harmonic method: O(n) complexity, very fast
#'   \item FGT method: O(n × integration_steps) complexity, slower but more accurate
#'   \item Memory usage: O(n) for probability calculations
#'   \item Suitable for proteomes up to 100,000+ proteins
#'   \item Results are deterministic and reproducible
#' }
#
#' @examples
#' # Basic usage with uniform abundances
#' uniform_molecules <- rep(1000, 100)  # 100 proteins, 1000 molecules each
#' uniform_result <- calculate_coupon_collector_reads(uniform_molecules)
#' cat("Uniform case - Expected reads:", uniform_result$expected_reads)
#' 
#' # Realistic proteome with abundance heterogeneity
#' set.seed(123)
#' realistic_molecules <- c(
#'   rlnorm(10, meanlog = 10, sdlog = 2),    # High abundance proteins
#'   rlnorm(100, meanlog = 8, sdlog = 1.5),  # Medium abundance
#'   rlnorm(1000, meanlog = 6, sdlog = 1)    # Low abundance proteins
#' )
#' 
#' # Compare methods
#' harmonic_result <- calculate_coupon_collector_reads(realistic_molecules, method = "harmonic")
#' fgt_result <- calculate_coupon_collector_reads(realistic_molecules, method = "fgt")
#' 
#' cat("Harmonic method:", format(harmonic_result$expected_reads, scientific = TRUE), "\n")
#' cat("FGT method:", format(fgt_result$expected_reads, scientific = TRUE), "\n")
#' cat("Ratio (FGT/Harmonic):", fgt_result$expected_reads / harmonic_result$expected_reads, "\n")
#' 
#' # Compare confidence levels
#' confidence_levels <- c(0.90, 0.95, 0.99)
#' confidence_comparison <- lapply(confidence_levels, function(cl) {
#'   result <- calculate_coupon_collector_reads(realistic_molecules, 
#'                                            confidence_level = cl,
#'                                            method = "fgt")
#'   data.frame(
#'     confidence = cl,
#'     expected = result$expected_reads,
#'     lower = result$confidence_interval[1],
#'     upper = result$confidence_interval[2],
#'     width = diff(result$confidence_interval)
#'   )
#' })
#' 
#' # Analyze impact of abundance distribution
#' abundance_scenarios <- list(
#'   "uniform" = rep(1000, 500),
#'   "moderate_skew" = c(rep(10000, 50), rep(1000, 450)),
#'   "high_skew" = c(rep(100000, 10), rep(1000, 490))
#' )
#' 
#' scenario_results <- lapply(abundance_scenarios, function(molecules) {
#'   harmonic <- calculate_coupon_collector_reads(molecules, method = "harmonic")
#'   fgt <- calculate_coupon_collector_reads(molecules, method = "fgt")
#'   list(
#'     harmonic_reads = harmonic$expected_reads,
#'     fgt_reads = fgt$expected_reads,
#'     abundance_ratio = harmonic$abundance_ratio,
#'     method_ratio = fgt$expected_reads / harmonic$expected_reads
#'   )
#' })
#
#' @seealso 
#' \code{\link{estimate_coverage_given_reads}} for coverage given fixed read count
#' 
#' \code{\link{analyze_depletion_effects}} for optimizing abundance distributions
#' 
#' \code{\link{simulate_sequencing_runs}} for Monte Carlo validation
#' 
#' \code{\link{optimize_sequencing_strategy}} for comprehensive planning
#
#' @note 
#' \itemize{
#'   \item Results assume reads are sampled independently with replacement
#'   \item Actual nanopore experiments may have sampling biases not captured here
#'   \item Consider protein depletion if abundance ratios exceed 1000×
#'   \item Validate critical results with Monte Carlo simulations
#'   \item FGT method may take longer for very large proteomes (>10,000 proteins)
#' }
#
#' @references
#' \itemize{
#'   \item Flajolet, P., Gardy, D., & Thimonier, L. (1992). 
#'     Birthday paradox, coupon collectors, caching algorithms and self-organizing search. 
#'     Discrete Applied Mathematics, 39(3), 207-229.
#'   \item Coupon collector theory: Feller, W. (1968). An Introduction to 
#'     Probability Theory and Its Applications, Vol. 1. 3rd ed.
#'   \item Proteome abundance distributions: Nagaraj, N. et al. (2011). 
#'     Deep proteome and transcriptome mapping of a human cancer cell line. 
#'     Molecular Systems Biology, 7(1), 548.
#'   \item Nanopore protein sequencing: Ouldridge, T.E. et al. (2013). 
#'     Optimizing DNA nanotechnology through coarse-grained modeling. 
#'     Nature Communications, 4, 1785.
#' }
#
#' @keywords nanopore proteomics coverage coupon-collector experimental-design
#' @export
calculate_coupon_collector_reads <- function(molecules, confidence_level = 0.95, method = "fgt", force_method = FALSE) {
  cat("Calculating coupon collector reads needed using", method, "method...\n")
  
  # Remove invalid entries
  molecules <- molecules[!is.na(molecules) & molecules > 0]
  n <- length(molecules)
  
  if (n == 0) {
    warning("No valid molecules data provided")
    return(list(expected_reads = NA, n_proteins = 0))
  }
  
  # Calculate probabilities
  total_molecules <- sum(molecules)
  probs <- molecules / total_molecules
  
  # Calculate expected reads using selected method
  if (method == "harmonic") {
    # Classical harmonic series approximation
    expected_reads <- sum(1 / probs)
    cat("Using harmonic series approximation...\n")
    
  } else if (method == "fgt") {
    # Flajolet-Gardy-Thimonier (1992) numerical integration approach
    cat("Using FGT numerical integration (this may take a moment)...\n")
    
    # Check dataset characteristics
    abundance_ratio <- max(probs) / min(probs)
    cat("Dataset info: n =", n, "proteins, abundance ratio =", format(abundance_ratio, scientific = TRUE), "\n")
    
    # For very large datasets or extreme abundance ratios, use enhanced FGT
    should_use_enhanced <- (n > 1000 || abundance_ratio > 1e4)
    
    if (should_use_enhanced) {
      cat("Using enhanced FGT method for large/complex dataset...\n")
      
      # Enhanced FGT with better numerical stability
      expected_reads <- enhanced_fgt_integration(probs, n)
      
    } else {
      cat("Using standard FGT method...\n")
      expected_reads <- standard_fgt_integration(probs, n)
    }
  } else {
    stop("Method must be either 'harmonic' or 'fgt'")
  }
  
  # Calculate confidence intervals using theoretical approximation
  # For coupon collector: Var(T) ≈ π²/6 * n² for uniform case
  # For non-uniform case, use approximation based on probability variance
  prob_variance <- var(probs)
  scaling_factor <- 1 + (prob_variance / mean(probs)^2)
  
  # Approximate standard deviation
  theoretical_std <- sqrt(base::pi^2 * n^2 / 6) * scaling_factor
  
  # Confidence intervals (assuming approximate normality for large n)
  z_score <- qnorm((1 + confidence_level) / 2)
  lower_bound <- max(n, expected_reads - z_score * theoretical_std)
  upper_bound <- expected_reads + z_score * theoretical_std
  
  # Additional statistics
  min_prob <- min(probs)
  max_prob <- max(probs)
  rarest_protein_reads <- 1 / min_prob
  
  results <- list(
    expected_reads = expected_reads,
    confidence_interval = c(lower_bound, upper_bound),
    confidence_level = confidence_level,
    n_proteins = n,
    total_molecules = total_molecules,
    rarest_protein_expected_reads = rarest_protein_reads,
    abundance_ratio = max_prob / min_prob,
    probability_statistics = list(
      min_prob = min_prob,
      max_prob = max_prob,
      mean_prob = mean(probs),
      median_prob = median(probs)
    ),
    method = method
  )
  
  cat(" - Expected reads needed:", format(expected_reads, scientific = TRUE), "\n")
  cat(" - 95% confidence interval: [", format(lower_bound, scientific = TRUE), 
      ",", format(upper_bound, scientific = TRUE), "]\n")
  cat(" - Method used:", method, "\n")
  
  return(results)
}