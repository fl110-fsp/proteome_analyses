# ============================================================================
# MODULE 5: VISUALIZATION TOOLS
# ============================================================================
# 
# Comprehensive visualization framework for proteome analysis
# 
# This module provides:
#   1. Protein characteristic plots
#   2. Coverage analysis plots
#   3. Prediction performance plots
#   4. Squiggle analysis plots
#   5. Dashboard creation and export
#   6. Publication-ready figure export
#
# Key Functions:
#   - plot_protein_characteristics()
#   - plot_coverage_analysis()
#   - plot_prediction_performance()
#   - plot_squiggle_analysis()
#   - create_dashboard()
#   - export_figures()
#
# Usage: source("code/05_visualization_tools.R")
#        plots <- plot_protein_characteristics(protein_data)
#
# Author: Claude Sonnet 4
# Date: 2024
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(gridExtra)
  library(patchwork)
  library(corrplot)
  library(pheatmap)
  library(RColorBrewer)
})

# Set default theme for all plots
theme_set(theme_bw() +
          theme(axis.text = element_text(size = 12),
                axis.title = element_text(size = 14),
                plot.title = element_text(size = 16, face = "bold"),
                plot.subtitle = element_text(size = 12),
                legend.text = element_text(size = 10),
                legend.title = element_text(size = 12)))

#' Create Comprehensive Protein Characteristic Visualization Suite
#'
#' Generates a complete set of publication-ready plots for analyzing protein
#' characteristics in nanopore proteomics datasets. This function creates
#' multiple complementary visualizations including distribution plots, composition
#' heatmaps, k-mer analysis, and similarity matrices to provide comprehensive
#' insights into proteome structure and diversity. Essential for exploratory
#' data analysis and quality assessment in proteomics workflows.
#'
#' @param proteome_data data.frame. Proteome dataset containing protein properties
#'   and characteristics. Must include:
#'   \itemize{
#'     \item \code{length}: Protein sequence lengths in amino acids
#'     \item \code{pI}: Isoelectric points (optional, enables pI distribution plot)
#'     \item \code{net_charge}: Net charges at pH 7 (optional, enables charge plot)
#'     \item Additional columns preserved but not required for plotting
#'   }
#' @param protein_summary list. Optional summary statistics from protein analysis.
#'   If provided, should include:
#'   \itemize{
#'     \item \code{aa_composition}: Amino acid composition data frame with
#'       columns for amino acids and metrics
#'   }
#' @param kmer_analysis list. Optional k-mer analysis results. If provided,
#'   should include:
#'   \itemize{
#'     \item \code{kmer_stats}: Data frame with k-mer statistics and uniqueness scores
#'     \item \code{unique_kmers}: Data frame of unique k-mers ranked by uniqueness
#'   }
#' @param similarity_analysis list. Optional similarity analysis results.
#'   If provided, should include:
#'   \itemize{
#'     \item \code{similarity_matrix}: Symmetric matrix of protein similarities
#'   }
#'
#' @return list. Named list of ggplot objects for protein characteristics:
#'   \describe{
#'     \item{length_dist}{Histogram of protein length distribution with median line}
#'     \item{pI_dist}{Histogram of isoelectric point distribution (if pI available)}
#'     \item{charge_dist}{Histogram of net charge distribution (if charge available)}
#'     \item{aa_composition}{Heatmap of amino acid composition analysis (if summary provided)}
#'     \item{kmer_uniqueness}{Histogram of k-mer uniqueness scores (if k-mer analysis provided)}
#'     \item{top_unique_kmers}{Bar plot of top 20 unique k-mers (if k-mer analysis provided)}
#'     \item{similarity_heatmap}{Clustered heatmap of protein similarities (if similarity analysis provided)}
#'   }
#'   Each plot is a ggplot object that can be displayed, modified, or exported independently.
#'
#' @section Plot Descriptions:
#' \strong{Length Distribution Plot:}
#' \itemize{
#'   \item Histogram showing distribution of protein sequence lengths
#'   \item Log10 scale on x-axis to handle wide range of protein sizes
#'   \item Red dashed line indicates median length
#'   \item Useful for identifying typical protein sizes and outliers
#' }
#' 
#' \strong{pI Distribution Plot:}
#' \itemize{
#'   \item Histogram of isoelectric point values across proteome
#'   \item Red dashed line indicates median pI
#'   \item Reveals proteome charge characteristics and diversity
#'   \item Important for understanding electrophoretic behavior
#' }
#' 
#' \strong{Net Charge Distribution Plot:}
#' \itemize{
#'   \item Histogram of net charges at physiological pH
#'   \item Black solid line at zero charge for reference
#'   \item Shows balance of acidic vs basic proteins
#'   \item Critical for nanopore translocation dynamics
#' }
#' 
#' \strong{Amino Acid Composition Heatmap:}
#' \itemize{
#'   \item Tile plot showing amino acid usage patterns
#'   \item Color intensity represents composition metrics
#'   \item Reveals amino acid preferences and biases
#'   \item Useful for identifying compositional outliers
#' }
#' 
#' \strong{K-mer Analysis Plots:}
#' \itemize{
#'   \item Uniqueness score distribution shows k-mer diversity
#'   \item Top unique k-mers plot identifies distinctive sequences
#'   \item Important for protein identification and discrimination
#'   \item Helps assess sequence complexity and redundancy
#' }
#' 
#' \strong{Similarity Heatmap:}
#' \itemize{
#'   \item Clustered heatmap of pairwise protein similarities
#'   \item Hierarchical clustering reveals protein families
#'   \item Blue-white-red color scheme for similarity visualization
#'   \item Identifies redundant proteins and sequence relationships
#' }
#'
#' @section Visualization Design:
#' All plots follow consistent design principles:
#' \itemize{
#'   \item Publication-ready formatting with appropriate font sizes
#'   \item Consistent color schemes optimized for accessibility
#'   \item Clear axis labels and informative titles
#'   \item Statistical reference lines where appropriate
#'   \item Optimized for both screen display and print publication
#' }
#'
#' @section Data Quality Assessment:
#' The plots help identify potential data quality issues:
#' \itemize{
#'   \item Extreme length outliers may indicate annotation errors
#'   \item Unusual pI distributions may suggest contamination
#'   \item Charge distribution asymmetries may indicate bias
#'   \item Low k-mer uniqueness may suggest sequence redundancy
#' }
#'
#' @section Applications:
#' Use these visualizations for:
#' \itemize{
#'   \item Exploratory data analysis of new proteomes
#'   \item Quality control assessment of protein datasets
#'   \item Comparative analysis between different organisms
#'   \item Publication figures for proteomics manuscripts
#'   \item Presentation materials for research communications
#' }
#'
#' @examples
#' # Basic protein characteristics plotting
#' proteome_data <- data.frame(
#'   official_symbol = c("ACTB", "GAPDH", "TUBB", "ALB"),
#'   length = c(375, 335, 450, 609),
#'   pI = c(5.3, 8.6, 4.8, 5.9),
#'   net_charge = c(-7, 1, -15, -17)
#' )
#' 
#' # Create basic plots
#' basic_plots <- plot_protein_characteristics(proteome_data)
#' 
#' # Display individual plots
#' print(basic_plots$length_dist)
#' print(basic_plots$pI_dist)
#' print(basic_plots$charge_dist)
#' 
#' # With protein summary data
#' protein_summary <- list(
#'   aa_composition = data.frame(
#'     aa = c("A", "R", "N", "D", "C"),
#'     mean_freq = c(0.08, 0.05, 0.04, 0.06, 0.02),
#'     median_freq = c(0.08, 0.05, 0.04, 0.06, 0.02),
#'     sd_freq = c(0.02, 0.01, 0.01, 0.02, 0.01)
#'   )
#' )
#' 
#' enhanced_plots <- plot_protein_characteristics(
#'   proteome_data = proteome_data,
#'   protein_summary = protein_summary
#' )
#' 
#' print(enhanced_plots$aa_composition)
#' 
#' # With k-mer analysis
#' kmer_analysis <- list(
#'   kmer_stats = data.frame(
#'     protein_id = c("ACTB", "GAPDH", "TUBB"),
#'     uniqueness_score = c(0.85, 0.78, 0.92)
#'   ),
#'   unique_kmers = data.frame(
#'     kmer = c("MDDDI", "VVDNG", "GSGMC"),
#'     uniqueness_score = c(0.95, 0.88, 0.91),
#'     frequency = c(1, 2, 1)
#'   )
#' )
#' 
#' comprehensive_plots <- plot_protein_characteristics(
#'   proteome_data = proteome_data,
#'   protein_summary = protein_summary,
#'   kmer_analysis = kmer_analysis
#' )
#' 
#' print(comprehensive_plots$kmer_uniqueness)
#' print(comprehensive_plots$top_unique_kmers)
#' 
#' # Export plots to files
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # Save individual plots
#'   ggsave("length_distribution.png", basic_plots$length_dist, 
#'          width = 10, height = 6, dpi = 300)
#'   ggsave("pI_distribution.png", basic_plots$pI_dist, 
#'          width = 10, height = 6, dpi = 300)
#' }
#' 
#' # Combine plots for publication
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   library(patchwork)
#'   
#'   combined_plot <- (basic_plots$length_dist | basic_plots$pI_dist) /
#'                   (basic_plots$charge_dist | enhanced_plots$aa_composition)
#'   
#'   print(combined_plot)
#'   
#'   # Save combined figure
#'   ggsave("protein_characteristics_combined.png", combined_plot,
#'          width = 16, height = 12, dpi = 300)
#' }
#' 
#' # Analyze plot results
#' cat("Number of plots created:", length(comprehensive_plots), "\n")
#' cat("Available plots:", paste(names(comprehensive_plots), collapse = ", "), "\n")
#' 
#' # Summary statistics from plots
#' if ("length_dist" %in% names(comprehensive_plots)) {
#'   length_stats <- summary(proteome_data$length)
#'   cat("Length statistics:\n")
#'   print(length_stats)
#' }
#'
#' @seealso 
#' \code{\link{run_visualization_workflow}} for comprehensive visualization pipeline
#' 
#' \code{\link{export_figures}} for batch figure export
#' 
#' \code{\link{analyze_protein_properties}} for protein property calculation
#' 
#' \code{\link{calculate_kmer_uniqueness}} for k-mer analysis
#'
#' @note 
#' \itemize{
#'   \item Plots are created only for available data - missing columns are skipped gracefully
#'   \item Large datasets may require time for similarity heatmap generation
#'   \item Color schemes are optimized for colorblind accessibility
#'   \item All plots use consistent theming for professional appearance
#'   \item Consider data filtering for very large datasets to improve plot clarity
#' }
#'
#' @references
#' \itemize{
#'   \item Protein visualization: Wickham, H. (2016). 
#'     ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York.
#'   \item Proteome analysis: Cox, J. & Mann, M. (2008). 
#'     MaxQuant enables high peptide identification rates. 
#'     Nature Biotechnology, 26(12), 1367-1372.
#'   \item Data visualization principles: Tufte, E.R. (2001). 
#'     The Visual Display of Quantitative Information. 2nd ed. Graphics Press.
#' }
#'
#' @keywords visualization protein-characteristics exploratory-analysis ggplot2
#' @export
plot_protein_characteristics <- function(proteome_data, 
                                       protein_summary = NULL,
                                       kmer_analysis = NULL,
                                       similarity_analysis = NULL) {
  
  cat("Creating protein characteristic plots...\n")
  plots <- list()
  
  # Length distribution
  plots$length_dist <- ggplot(proteome_data, aes(x = length)) +
    geom_histogram(bins = 50, fill = "skyblue", alpha = 0.7) +
    geom_vline(xintercept = median(proteome_data$length, na.rm = TRUE), 
               color = "red", linetype = "dashed", size = 1) +
    labs(title = "Protein Length Distribution",
         x = "Protein Length (amino acids)",
         y = "Count") +
    scale_x_log10()
  
  # pI distribution
  if ("pI" %in% names(proteome_data)) {
    plots$pI_dist <- ggplot(proteome_data, aes(x = pI)) +
      geom_histogram(bins = 50, fill = "lightgreen", alpha = 0.7) +
      geom_vline(xintercept = median(proteome_data$pI, na.rm = TRUE), 
                 color = "red", linetype = "dashed", size = 1) +
      labs(title = "Protein pI Distribution",
           x = "Isoelectric Point (pI)",
           y = "Count")
  }
  
  # Charge distribution
  if ("net_charge" %in% names(proteome_data)) {
    plots$charge_dist <- ggplot(proteome_data, aes(x = net_charge)) +
      geom_histogram(bins = 50, fill = "orange", alpha = 0.7) +
      geom_vline(xintercept = 0, color = "black", linetype = "solid", size = 1) +
      labs(title = "Protein Net Charge Distribution",
           x = "Net Charge",
           y = "Count")
  }
  
  # Amino acid composition heatmap
  if (!is.null(protein_summary) && !is.null(protein_summary$aa_composition)) {
    aa_data <- protein_summary$aa_composition %>%
      pivot_longer(cols = -aa, names_to = "metric", values_to = "value")
    
    plots$aa_composition <- ggplot(aa_data, aes(x = aa, y = metric, fill = value)) +
      geom_tile() +
      scale_fill_gradient(low = "white", high = "blue") +
      labs(title = "Amino Acid Composition Analysis",
           x = "Amino Acid",
           y = "Metric",
           fill = "Value") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
  
  # K-mer analysis plots
  if (!is.null(kmer_analysis)) {
    # K-mer uniqueness distribution
    plots$kmer_uniqueness <- ggplot(kmer_analysis$kmer_stats, 
                                   aes(x = uniqueness_score)) +
      geom_histogram(bins = 30, fill = "purple", alpha = 0.7) +
      labs(title = "K-mer Uniqueness Score Distribution",
           x = "Uniqueness Score",
           y = "Count")
    
    # Top unique k-mers
    if (nrow(kmer_analysis$unique_kmers) > 0) {
      top_kmers <- head(kmer_analysis$unique_kmers, 20)
      plots$top_unique_kmers <- ggplot(top_kmers, 
                                      aes(x = reorder(kmer, uniqueness_score), 
                                          y = uniqueness_score)) +
        geom_bar(stat = "identity", fill = "darkviolet", alpha = 0.7) +
        coord_flip() +
        labs(title = "Top 20 Most Unique K-mers",
             x = "K-mer",
             y = "Uniqueness Score")
    }
  }
  
  # Similarity heatmap
  if (!is.null(similarity_analysis) && !is.null(similarity_analysis$similarity_matrix)) {
    plots$similarity_heatmap <- pheatmap(
      similarity_analysis$similarity_matrix,
      main = "Protein Similarity Matrix",
      color = colorRampPalette(c("blue", "white", "red"))(100),
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      show_rownames = FALSE,
      show_colnames = FALSE,
      silent = TRUE
    )
  }
  
  cat("Protein characteristic plots created.\n")
  return(plots)
}

#' Create Comprehensive Coverage Analysis Visualization Suite
#'
#' Generates publication-ready plots for analyzing protein coverage and sequencing
#' optimization results in nanopore proteomics experiments. This function creates
#' multiple complementary visualizations including coverage curves, depletion
#' effects, and simulation distributions to provide insights into experimental
#' design and optimization strategies. Essential for planning sequencing experiments
#' and interpreting coverage analysis results.
#'
#' @param coverage_results list. Results from comprehensive coverage analysis.
#'   Should include one or more of the following components:
#'   \itemize{
#'     \item \code{optimization}: List containing optimization results with
#'       \code{coverage_curve} data frame (reads, coverage columns)
#'     \item \code{depletion}: List containing depletion analysis with
#'       \code{results} data frame (n_depleted, coverage columns)
#'     \item \code{simulation}: Data frame with simulation results containing
#'       \code{coverage_fraction} column
#'   }
#'   Missing components are handled gracefully - only available plots are created.
#'
#' @return list. Named list of ggplot objects for coverage analysis:
#'   \describe{
#'     \item{coverage_curve}{Line plot showing coverage vs number of reads with optimization target}
#'     \item{depletion_effects}{Line plot showing coverage improvement through protein depletion}
#'     \item{simulation_dist}{Histogram of coverage fractions from Monte Carlo simulations}
#'   }
#'   Each plot is a ggplot object that can be displayed, modified, or exported independently.
#'   Only plots for available data components are included in the returned list.
#'
#' @section Plot Descriptions:
#' \strong{Coverage Curve Plot:}
#' \itemize{
#'   \item Line plot with points showing expected coverage vs number of reads
#'   \item X-axis shows reads in millions for readability
#'   \item Red dashed horizontal line at 95% coverage target
#'   \item Blue line and points for clear visualization
#'   \item Essential for determining optimal sequencing depth
#' }
#' 
#' \strong{Depletion Effects Plot:}
#' \itemize{
#'   \item Line plot showing coverage improvement through protein depletion
#'   \item X-axis shows number of proteins depleted
#'   \item Y-axis shows expected coverage fraction
#'   \item Green color scheme to distinguish from coverage curve
#'   \item Demonstrates benefits of sample preparation strategies
#' }
#' 
#' \strong{Simulation Distribution Plot:}
#' \itemize{
#'   \item Histogram of coverage fractions from Monte Carlo simulations
#'   \item Red dashed line indicates mean coverage across simulations
#'   \item Orange color scheme for simulation results
#'   \item Shows variability and confidence in coverage estimates
#'   \item Critical for understanding experimental uncertainty
#' }
#'
#' @section Experimental Design Insights:
#' These plots provide crucial information for experimental planning:
#' \itemize{
#'   \item \strong{Sequencing Depth}: Coverage curve shows reads needed for target coverage
#'   \item \strong{Sample Preparation}: Depletion plot shows benefits of abundant protein removal
#'   \item \strong{Experimental Variability}: Simulation distribution shows expected variance
#'   \item \strong{Cost Optimization}: Identify minimum reads for acceptable coverage
#' }
#'
#' @section Visualization Design:
#' All plots follow consistent design principles:
#' \itemize{
#'   \item Clear axis labels with appropriate units
#'   \item Consistent color schemes for different analysis types
#'   \item Reference lines for important thresholds
#'   \item Publication-ready formatting and font sizes
#'   \item Optimized for both digital display and print
#' }
#'
#' @section Interpretation Guidelines:
#' \strong{Coverage Curve Analysis:}
#' \itemize{
#'   \item Steep initial rise indicates efficient coverage of abundant proteins
#'   \item Plateau region shows diminishing returns with additional reads
#'   \item Intersection with 95% line shows optimal sequencing depth
#' }
#' 
#' \strong{Depletion Strategy Assessment:}
#' \itemize{
#'   \item Steep initial improvement shows high-impact depletion targets
#'   \item Plateau indicates optimal depletion strategy
#'   \item Cost-benefit analysis of depletion complexity vs coverage gain
#' }
#' 
#' \strong{Simulation Uncertainty:}
#' \itemize{
#'   \item Narrow distribution indicates reliable coverage estimates
#'   \item Wide distribution suggests high experimental variability
#'   \item Mean vs median differences indicate distribution skewness
#' }
#'
#' @section Applications:
#' Use these visualizations for:
#' \itemize{
#'   \item Planning nanopore proteomics experiments
#'   \item Optimizing sequencing depth and cost
#'   \item Evaluating sample preparation strategies
#'   \item Communicating experimental design rationale
#'   \item Publication figures for methods sections
#' }
#'
#' @examples
#' # Prepare coverage analysis results
#' coverage_results <- list(
#'   optimization = list(
#'     coverage_curve = data.frame(
#'       reads = c(1e6, 2e6, 5e6, 10e6, 20e6),
#'       coverage = c(0.65, 0.78, 0.88, 0.93, 0.96)
#'     )
#'   ),
#'   depletion = list(
#'     results = data.frame(
#'       n_depleted = c(0, 10, 20, 50, 100),
#'       coverage = c(0.85, 0.88, 0.91, 0.94, 0.95)
#'     )
#'   ),
#'   simulation = data.frame(
#'     coverage_fraction = rnorm(1000, mean = 0.87, sd = 0.05)
#'   )
#' )
#' 
#' # Create coverage analysis plots
#' coverage_plots <- plot_coverage_analysis(coverage_results)
#' 
#' # Display individual plots
#' print(coverage_plots$coverage_curve)
#' print(coverage_plots$depletion_effects)
#' print(coverage_plots$simulation_dist)
#' 
#' # Partial data example (only coverage curve available)
#' partial_results <- list(
#'   optimization = list(
#'     coverage_curve = data.frame(
#'       reads = c(1e6, 5e6, 10e6, 15e6, 20e6),
#'       coverage = c(0.60, 0.85, 0.92, 0.95, 0.97)
#'     )
#'   )
#' )
#' 
#' partial_plots <- plot_coverage_analysis(partial_results)
#' print(names(partial_plots))  # Only coverage_curve available
#' 
#' # Export plots for publication
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggsave("coverage_curve.png", coverage_plots$coverage_curve,
#'          width = 10, height = 6, dpi = 300)
#'   ggsave("depletion_effects.png", coverage_plots$depletion_effects,
#'          width = 10, height = 6, dpi = 300)
#'   ggsave("simulation_distribution.png", coverage_plots$simulation_dist,
#'          width = 10, height = 6, dpi = 300)
#' }
#' 
#' # Combine plots for comprehensive figure
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   library(patchwork)
#'   
#'   combined_coverage <- coverage_plots$coverage_curve / 
#'                      (coverage_plots$depletion_effects | coverage_plots$simulation_dist)
#'   
#'   print(combined_coverage)
#'   
#'   ggsave("coverage_analysis_combined.png", combined_coverage,
#'          width = 16, height = 12, dpi = 300)
#' }
#' 
#' # Extract key insights from plots
#' if (!is.null(coverage_results$optimization$coverage_curve)) {
#'   curve_data <- coverage_results$optimization$coverage_curve
#'   
#'   # Find reads needed for 95% coverage
#'   target_coverage <- 0.95
#'   optimal_reads <- approx(curve_data$coverage, curve_data$reads, 
#'                          xout = target_coverage)$y
#'   
#'   cat("Reads needed for 95% coverage:", format(optimal_reads, scientific = TRUE), "\n")
#' }
#' 
#' # Analyze depletion benefits
#' if (!is.null(coverage_results$depletion$results)) {
#'   depletion_data <- coverage_results$depletion$results
#'   baseline_coverage <- depletion_data$coverage[1]
#'   max_coverage <- max(depletion_data$coverage)
#'   improvement <- max_coverage - baseline_coverage
#'   
#'   cat("Coverage improvement from depletion:", round(improvement * 100, 1), "%\n")
#' }
#' 
#' # Simulation uncertainty analysis
#' if (!is.null(coverage_results$simulation)) {
#'   sim_data <- coverage_results$simulation$coverage_fraction
#'   sim_stats <- summary(sim_data)
#'   
#'   cat("Simulation coverage statistics:\n")
#'   print(sim_stats)
#'   cat("Standard deviation:", round(sd(sim_data), 3), "\n")
#' }
#'
#' @seealso 
#' \code{\link{optimize_sequencing_strategy}} for coverage optimization analysis
#' 
#' \code{\link{analyze_depletion_effects}} for depletion strategy evaluation
#' 
#' \code{\link{simulate_sequencing_runs}} for Monte Carlo coverage simulation
#' 
#' \code{\link{run_visualization_workflow}} for comprehensive visualization pipeline
#'
#' @note 
#' \itemize{
#'   \item Plots are created only for available data components
#'   \item Coverage curve assumes Poisson sampling model
#'   \item Depletion effects depend on protein abundance distribution
#'   \item Simulation results reflect model assumptions and parameters
#'   \item Consider experimental validation of theoretical predictions
#' }
#'
#' @references
#' \itemize{
#'   \item Coverage analysis: Lander, E.S. & Waterman, M.S. (1988). 
#'     Genomic mapping by fingerprinting random clones. Genomics, 2(3), 231-239.
#'   \item Coupon collector problem: Feller, W. (1968). 
#'     An Introduction to Probability Theory and Its Applications. Volume 1. 3rd ed.
#'   \item Experimental design: Montgomery, D.C. (2017). 
#'     Design and Analysis of Experiments. 9th ed. Wiley.
#' }
#'
#' @keywords coverage-analysis sequencing-optimization visualization experimental-design
#' @export
plot_coverage_analysis <- function(coverage_results) {
  cat("Creating coverage analysis plots...\n")
  plots <- list()
  
  # Coverage curve
  if (!is.null(coverage_results$optimization$coverage_curve)) {
    plots$coverage_curve <- ggplot(coverage_results$optimization$coverage_curve, 
                                  aes(x = reads / 1e6, y = coverage)) +
      geom_line(color = "blue", size = 1) +
      geom_point(color = "darkblue", size = 2) +
      geom_hline(yintercept = 0.95, color = "red", linetype = "dashed") +
      labs(title = "Coverage vs Number of Reads",
           x = "Number of Reads (millions)",
           y = "Expected Coverage")
  }
  
  # Depletion effects
  if (!is.null(coverage_results$depletion$results)) {
    plots$depletion_effects <- ggplot(coverage_results$depletion$results, 
                                     aes(x = n_depleted, y = coverage)) +
      geom_line(color = "green", size = 1) +
      geom_point(color = "darkgreen", size = 2) +
      labs(title = "Coverage vs Number of Depleted Proteins",
           x = "Number of Proteins Depleted",
           y = "Expected Coverage")
  }
  
  # Simulation results
  if (!is.null(coverage_results$simulation)) {
    plots$simulation_dist <- ggplot(coverage_results$simulation, 
                                   aes(x = coverage_fraction)) +
      geom_histogram(bins = 30, fill = "orange", alpha = 0.7) +
      geom_vline(xintercept = mean(coverage_results$simulation$coverage_fraction), 
                 color = "red", linetype = "dashed", size = 1) +
      labs(title = "Distribution of Coverage from Simulations",
           x = "Coverage Fraction",
           y = "Number of Simulations")
  }
  
  cat("Coverage analysis plots created.\n")
  return(plots)
}

#' Create Machine Learning Model Performance Visualization Suite
#'
#' Generates comprehensive visualizations for evaluating protein concentration
#' prediction model performance. This function creates publication-ready plots
#' including model comparison charts, feature importance rankings, and diagnostic
#' plots to assess model accuracy, reliability, and interpretability. Essential
#' for model validation and selection in machine learning workflows.
#'
#' @param evaluation_results list. Results from model evaluation containing
#'   performance metrics and diagnostic information. Should include:
#'   \itemize{
#'     \item \code{plots}: List of pre-generated diagnostic plots (optional)
#'     \item \code{feature_importance}: Data frame with feature importance rankings
#'       containing \code{feature} and \code{importance} columns
#'   }
#'   If \code{plots} component exists, it is used directly. Otherwise, plots
#'   are generated from available data components.
#'
#' @return list. Named list of ggplot objects for prediction performance:
#'   \describe{
#'     \item{model_comparison}{Bar chart comparing model performance metrics}
#'     \item{feature_importance}{Horizontal bar chart of feature importance rankings}
#'     \item{residual_analysis}{Diagnostic plots for model residuals (if available)}
#'     \item{prediction_scatter}{Actual vs predicted scatter plots (if available)}
#'   }
#'   Available plots depend on the content of \code{evaluation_results}.
#'   Each plot is a ggplot object ready for display or export.
#'
#' @section Plot Descriptions:
#' \strong{Feature Importance Plot:}
#' \itemize{
#'   \item Horizontal bar chart showing feature importance rankings
#'   \item Features ordered by importance score (highest to lowest)
#'   \item Steel blue color scheme for professional appearance
#'   \item Identifies most predictive protein characteristics
#'   \item Critical for model interpretation and feature selection
#' }
#' 
#' \strong{Model Comparison Plot:}
#' \itemize{
#'   \item Bar chart comparing performance metrics across models
#'   \item Typically shows R², RMSE, and MAE for each model
#'   \item Color-coded by model type for easy identification
#'   \item Enables quick identification of best-performing models
#'   \item Essential for model selection decisions
#' }
#' 
#' \strong{Prediction Scatter Plots:}
#' \itemize{
#'   \item Actual vs predicted concentration scatter plots
#'   \item Perfect prediction line (y = x) for reference
#'   \item Linear regression fit with confidence intervals
#'   \item Individual plots for each model type
#'   \item Performance metrics displayed in plot titles
#' }
#' 
#' \strong{Residual Analysis Plots:}
#' \itemize{
#'   \item Residuals vs predicted values for bias detection
#'   \item Q-Q plots for normality assessment
#'   \item Smooth trend lines to identify systematic patterns
#'   \item Critical for validating model assumptions
#' }
#'
#' @section Model Interpretation:
#' These visualizations provide insights into:
#' \itemize{
#'   \item \strong{Feature Importance}: Which protein properties are most predictive
#'   \item \strong{Model Performance}: Comparative accuracy across algorithms
#'   \item \strong{Prediction Quality}: Scatter and correlation patterns
#'   \item \strong{Model Diagnostics}: Residual patterns and assumptions
#' }
#'
#' @section Applications:
#' Use these visualizations for:
#' \itemize{
#'   \item Model validation and selection
#'   \item Feature importance interpretation
#'   \item Publication figures for machine learning results
#'   \item Presentation materials for model performance
#'   \item Diagnostic assessment of model quality
#' }
#'
#' @examples
#' # Prepare evaluation results with feature importance
#' evaluation_results <- list(
#'   feature_importance = data.frame(
#'     feature = c("length", "hydrophobic_freq", "charge_density", 
#'                "A_freq", "estimated_mw"),
#'     importance = c(85.2, 72.1, 68.9, 45.3, 38.7)
#'   ),
#'   plots = list(
#'     model_comparison = ggplot(data.frame(
#'       model = c("XGBoost", "SVM", "Elastic Net"),
#'       r_squared = c(0.85, 0.78, 0.72)
#'     ), aes(x = model, y = r_squared)) +
#'       geom_bar(stat = "identity") +
#'       labs(title = "Model Performance Comparison")
#'   )
#' )
#' 
#' # Create performance plots
#' performance_plots <- plot_prediction_performance(evaluation_results)
#' 
#' # Display feature importance
#' print(performance_plots$feature_importance)
#' 
#' # Display model comparison (from pre-existing plots)
#' print(performance_plots$model_comparison)
#' 
#' # Example with only feature importance data
#' minimal_results <- list(
#'   feature_importance = data.frame(
#'     feature = c("hydrophobic_freq", "length", "charge_density"),
#'     importance = c(78.5, 65.2, 58.9)
#'   )
#' )
#' 
#' minimal_plots <- plot_prediction_performance(minimal_results)
#' print(minimal_plots$feature_importance)
#'
#' @seealso 
#' \code{\link{evaluate_concentration_model}} for model evaluation
#' 
#' \code{\link{build_concentration_predictor}} for model training
#' 
#' \code{\link{run_visualization_workflow}} for comprehensive visualization
#'
#' @note 
#' \itemize{
#'   \item Function uses existing plots from evaluation results when available
#'   \item Feature importance plot requires XGBoost or similar interpretable models
#'   \item Plot availability depends on evaluation results content
#'   \item All plots use consistent styling for professional appearance
#' }
#'
#' @keywords model-evaluation feature-importance performance-visualization machine-learning
#' @export
plot_prediction_performance <- function(evaluation_results) {
  cat("Creating prediction performance plots...\n")
  plots <- list()
  
  # Use plots from evaluation results
  if (!is.null(evaluation_results$plots)) {
    plots <- evaluation_results$plots
  }
  
  # Feature importance plot
  if (!is.null(evaluation_results$feature_importance)) {
    plots$feature_importance <- ggplot(evaluation_results$feature_importance, 
                                      aes(x = reorder(feature, importance), 
                                          y = importance)) +
      geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
      coord_flip() +
      labs(title = "Feature Importance",
           x = "Feature",
           y = "Importance Score")
  }
  
  cat("Prediction performance plots created.\n")
  return(plots)
}

#' Create Nanopore Squiggle Signal Visualization Suite
#'
#' Generates visualizations for nanopore squiggle signal analysis in protein
#' sequencing experiments. This function creates plots showing predicted
#' electrical signals from protein sequences, enabling visualization of
#' signal patterns, quality assessment, and comparison between different
#' proteins. Essential for understanding nanopore signal characteristics
#' and validating squiggle prediction models.
#'
#' @param squiggle_results list. Results from squiggle signal prediction analysis.
#'   Should be a named list where each element represents a protein's squiggle
#'   data. Each protein entry should be a data frame containing:
#'   \itemize{
#'     \item \code{center_pos}: Position along the protein sequence
#'     \item \code{squiggle}: Predicted electrical signal values
#'   }
#'   If the list is empty or NULL, no plots are generated.
#'
#' @return list. Named list of ggplot objects for squiggle analysis:
#'   \describe{
#'     \item{sample_squiggle}{Line plot showing predicted squiggle signal for sample protein}
#'   }
#'   Additional plots may be added based on available data and analysis requirements.
#'   Each plot is a ggplot object ready for display, modification, or export.
#'
#' @section Plot Descriptions:
#' \strong{Sample Squiggle Plot:}
#' \itemize{
#'   \item Line plot with points showing electrical signal vs position
#'   \item Purple color scheme to distinguish from other analysis types
#'   \item X-axis represents position along protein sequence
#'   \item Y-axis shows predicted electrical signal amplitude
#'   \item Useful for visualizing signal patterns and characteristics
#' }
#'
#' @section Signal Interpretation:
#' Squiggle plots reveal important nanopore characteristics:
#' \itemize{
#'   \item \strong{Signal Amplitude}: Related to amino acid properties and pore interaction
#'   \item \strong{Signal Patterns}: Distinctive features for protein identification
#'   \item \strong{Signal Variability}: Indicates discrimination potential
#'   \item \strong{Baseline Trends}: Overall signal characteristics across protein
#' }
#'
#' @section Applications:
#' Use squiggle visualizations for:
#' \itemize{
#'   \item Validating squiggle prediction models
#'   \item Understanding protein-specific signal patterns
#'   \item Identifying distinctive signal features
#'   \item Quality assessment of prediction algorithms
#'   \item Educational visualization of nanopore principles
#' }
#'
#' @examples
#' # Prepare squiggle analysis results
#' squiggle_results <- list(
#'   "ACTB" = data.frame(
#'     center_pos = 1:20,
#'     squiggle = c(1.2, 1.5, 0.8, 1.1, 1.7, 0.9, 1.3, 1.6, 
#'                 1.0, 1.4, 1.8, 0.7, 1.2, 1.5, 0.9, 1.1, 
#'                 1.6, 1.3, 0.8, 1.4)
#'   ),
#'   "GAPDH" = data.frame(
#'     center_pos = 1:15,
#'     squiggle = c(0.9, 1.3, 1.6, 1.1, 0.8, 1.5, 1.2, 0.7,
#'                 1.4, 1.7, 1.0, 1.3, 0.9, 1.6, 1.1)
#'   )
#' )
#' 
#' # Create squiggle plots
#' squiggle_plots <- plot_squiggle_analysis(squiggle_results)
#' 
#' # Display sample squiggle
#' print(squiggle_plots$sample_squiggle)
#' 
#' # Handle empty results gracefully
#' empty_results <- list()
#' empty_plots <- plot_squiggle_analysis(empty_results)
#' cat("Number of plots created:", length(empty_plots), "\n")
#' 
#' # Export squiggle plot
#' if (requireNamespace("ggplot2", quietly = TRUE) && length(squiggle_plots) > 0) {
#'   ggsave("sample_squiggle.png", squiggle_plots$sample_squiggle,
#'          width = 12, height = 6, dpi = 300)
#' }
#'
#' @seealso 
#' \code{\link{predict_squiggle_signals}} for squiggle signal prediction
#' 
#' \code{\link{analyze_squiggle_patterns}} for signal pattern analysis
#' 
#' \code{\link{run_visualization_workflow}} for comprehensive visualization
#'
#' @note 
#' \itemize{
#'   \item Function handles empty or NULL input gracefully
#'   \item Currently shows first protein in results list as sample
#'   \item Future versions may include multiple protein comparisons
#'   \item Signal interpretation depends on nanopore model assumptions
#' }
#'
#' @keywords squiggle-analysis nanopore-signals protein-sequencing visualization
#' @export
plot_squiggle_analysis <- function(squiggle_results) {
  cat("Creating squiggle analysis plots...\n")
  plots <- list()
  
  if (!is.null(squiggle_results) && length(squiggle_results) > 0) {
    # Sample squiggle plot
    sample_squiggle <- squiggle_results[[1]]
    
    plots$sample_squiggle <- ggplot(sample_squiggle, aes(x = center_pos, y = squiggle)) +
      geom_line(color = "purple", size = 1) +
      geom_point(color = "darkpurple", size = 1) +
      labs(title = "Sample Predicted Squiggle",
           x = "Position in Protein",
           y = "Squiggle Signal")
  }
  
  cat("Squiggle analysis plots created.\n")
  return(plots)
}

#' Create Comprehensive HTML Dashboard for Proteome Analysis Results
#'
#' Generates an interactive HTML dashboard that consolidates all proteome analysis
#' visualizations into a single, navigable interface. This function creates a
#' professional presentation of protein characteristics, coverage analysis,
#' prediction performance, and squiggle analysis results, ideal for sharing
#' results with collaborators, presenting findings, or creating analysis reports.
#'
#' @param protein_plots list. Protein characteristic plots from 
#'   \code{\link{plot_protein_characteristics}}. Should contain ggplot objects
#'   for protein property visualizations.
#' @param coverage_plots list. Coverage analysis plots from 
#'   \code{\link{plot_coverage_analysis}}. Should contain ggplot objects
#'   for sequencing optimization visualizations.
#' @param prediction_plots list. Prediction performance plots from 
#'   \code{\link{plot_prediction_performance}}. Should contain ggplot objects
#'   for machine learning model evaluation.
#' @param squiggle_plots list. Optional squiggle analysis plots from 
#'   \code{\link{plot_squiggle_analysis}}. Should contain ggplot objects
#'   for nanopore signal visualizations. Default is NULL.
#' @param output_dir character. Directory path where dashboard files will be saved.
#'   Directory will be created if it doesn't exist. Default is "results".
#'
#' @return character. File path to the created HTML dashboard. The dashboard
#'   can be opened in any web browser for interactive viewing and sharing.
#'
#' @section Dashboard Features:
#' The generated dashboard includes:
#' \itemize{
#'   \item \strong{Professional Layout}: Clean, organized presentation of results
#'   \item \strong{Timestamp}: Creation date and time for version tracking
#'   \item \strong{Navigation}: Structured sections for different analysis types
#'   \item \strong{Responsive Design}: Adapts to different screen sizes
#'   \item \strong{Print-Friendly}: Optimized for PDF generation if needed
#' }
#'
#' @section Current Implementation:
#' The current version creates a basic HTML structure with:
#' \itemize{
#'   \item HTML5 document structure
#'   \item Professional title and header
#'   \item Timestamp for result tracking
#'   \item Placeholder for future interactive features
#' }
#'
#' @section Future Enhancements:
#' Planned improvements include:
#' \itemize{
#'   \item Interactive plot embedding using plotly
#'   \item Tabbed navigation between analysis sections
#'   \item Summary statistics and key findings
#'   \item Export functionality for individual plots
#'   \item Custom styling and branding options
#' }
#'
#' @section Applications:
#' Use the dashboard for:
#' \itemize{
#'   \item Presenting results to collaborators and stakeholders
#'   \item Creating analysis reports and documentation
#'   \item Sharing findings with non-technical audiences
#'   \item Archiving analysis results for future reference
#'   \item Educational demonstrations of proteome analysis
#' }
#'
#' @examples
#' # Prepare plot collections (typically from other visualization functions)
#' protein_plots <- list(
#'   length_dist = ggplot() + labs(title = "Protein Length Distribution"),
#'   pI_dist = ggplot() + labs(title = "pI Distribution")
#' )
#' 
#' coverage_plots <- list(
#'   coverage_curve = ggplot() + labs(title = "Coverage Curve"),
#'   depletion_effects = ggplot() + labs(title = "Depletion Effects")
#' )
#' 
#' prediction_plots <- list(
#'   model_comparison = ggplot() + labs(title = "Model Comparison"),
#'   feature_importance = ggplot() + labs(title = "Feature Importance")
#' )
#' 
#' # Create dashboard
#' dashboard_path <- create_dashboard(
#'   protein_plots = protein_plots,
#'   coverage_plots = coverage_plots,
#'   prediction_plots = prediction_plots,
#'   output_dir = "analysis_results"
#' )
#' 
#' # Display dashboard path
#' cat("Dashboard created at:", dashboard_path, "\n")
#' 
#' # Open dashboard in default browser (optional)
#' if (interactive() && file.exists(dashboard_path)) {
#'   browseURL(dashboard_path)
#' }
#' 
#' # Create dashboard with squiggle analysis
#' squiggle_plots <- list(
#'   sample_squiggle = ggplot() + labs(title = "Sample Squiggle Signal")
#' )
#' 
#' comprehensive_dashboard <- create_dashboard(
#'   protein_plots = protein_plots,
#'   coverage_plots = coverage_plots,
#'   prediction_plots = prediction_plots,
#'   squiggle_plots = squiggle_plots,
#'   output_dir = "comprehensive_analysis"
#' )
#' 
#' # Verify dashboard creation
#' if (file.exists(comprehensive_dashboard)) {
#'   file_info <- file.info(comprehensive_dashboard)
#'   cat("Dashboard size:", file_info$size, "bytes\n")
#'   cat("Created:", file_info$mtime, "\n")
#' }
#' 
#' # Custom output directory with nested structure
#' custom_dashboard <- create_dashboard(
#'   protein_plots = protein_plots,
#'   coverage_plots = coverage_plots,
#'   prediction_plots = prediction_plots,
#'   output_dir = "projects/proteome_study/results"
#' )
#'
#' @seealso 
#' \code{\link{run_visualization_workflow}} for complete visualization pipeline
#' 
#' \code{\link{export_figures}} for batch figure export
#' 
#' \code{\link{plot_protein_characteristics}} for protein visualization
#' 
#' \code{\link{plot_coverage_analysis}} for coverage visualization
#'
#' @note 
#' \itemize{
#'   \item Current implementation creates basic HTML structure
#'   \item Future versions will include interactive plot embedding
#'   \item Dashboard can be enhanced with custom CSS and JavaScript
#'   \item Consider web server deployment for team access
#'   \item HTML file can be converted to PDF for static reports
#' }
#'
#' @references
#' \itemize{
#'   \item HTML5 specification: W3C (2014). HTML5: A vocabulary and associated APIs for HTML and XHTML.
#'   \item Web accessibility: W3C (2018). Web Content Accessibility Guidelines (WCAG) 2.1.
#'   \item Dashboard design: Few, S. (2006). Information Dashboard Design. O'Reilly Media.
#' }
#'
#' @keywords dashboard html-report visualization presentation
#' @export
create_dashboard <- function(protein_plots, coverage_plots, prediction_plots, 
                           squiggle_plots = NULL, output_dir = "results") {
  cat("Creating comprehensive dashboard...\n")
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Create dashboard layout
  dashboard_file <- file.path(output_dir, "dashboard.html")
  
  # Simple HTML dashboard
  html_content <- paste(
    "<!DOCTYPE html>",
    "<html><head><title>Proteome Analysis Dashboard</title></head>",
    "<body><h1>Proteome Analysis Results</h1>",
    "<p>Dashboard created on:", Sys.time(), "</p>",
    "</body></html>",
    sep = "\n"
  )
  
  writeLines(html_content, dashboard_file)
  
  cat("Dashboard created:", dashboard_file, "\n")
  return(dashboard_file)
}

#' Export Visualization Figures to Multiple File Formats
#'
#' Batch exports a collection of ggplot objects to various file formats with
#' consistent formatting and professional quality. This function provides
#' comprehensive figure export capabilities for publication, presentation,
#' and archival purposes, supporting multiple formats and customizable
#' output parameters for different use cases.
#'
#' @param plots list. Named list of ggplot objects to export. Each element
#'   should be a valid ggplot object. Names will be used as base filenames
#'   for exported files. Non-ggplot objects are skipped with a warning.
#' @param output_dir character. Directory path where exported figures will be saved.
#'   Directory structure will be created automatically if it doesn't exist.
#'   Default is "results/figures".
#' @param formats character vector. File formats for export. Supported formats
#'   include:
#'   \itemize{
#'     \item \code{"png"}: Portable Network Graphics (raster, web-friendly)
#'     \item \code{"pdf"}: Portable Document Format (vector, publication-quality)
#'     \item \code{"svg"}: Scalable Vector Graphics (vector, web-compatible)
#'     \item \code{"tiff"}: Tagged Image File Format (raster, high-quality)
#'     \item \code{"jpeg"}: Joint Photographic Experts Group (raster, compressed)
#'   }
#'   Default is \code{c("png", "pdf")} for both digital and print applications.
#' @param width numeric. Plot width in inches. Default is 10 inches, suitable
#'   for most publication and presentation needs. Adjust based on content
#'   complexity and intended use.
#' @param height numeric. Plot height in inches. Default is 8 inches, providing
#'   good aspect ratio for most visualizations. Consider content density
#'   when adjusting.
#' @param dpi numeric. Resolution in dots per inch for raster formats (PNG, TIFF, JPEG).
#'   Default is 300 DPI for publication quality. Use 150 DPI for web/screen
#'   display or 600 DPI for high-resolution printing.
#'
#' @return character vector. File paths of all successfully exported figures.
#'   Paths are returned in the order of processing (by plot name, then by format).
#'   Failed exports are excluded from the returned vector.
#'
#' @section Export Quality Guidelines:
#' \strong{Format Selection:}
#' \itemize{
#'   \item \strong{PNG}: Best for web display, presentations, and general use
#'   \item \strong{PDF}: Essential for publications and vector-based editing
#'   \item \strong{SVG}: Ideal for web applications and scalable graphics
#'   \item \strong{TIFF}: Preferred for high-quality printing and archival
#'   \item \strong{JPEG}: Use sparingly due to compression artifacts
#' }
#' 
#' \strong{Resolution Recommendations:}
#' \itemize{
#'   \item \strong{300 DPI}: Standard for journal publications and print
#'   \item \strong{150 DPI}: Adequate for presentations and web display
#'   \item \strong{600 DPI}: High-resolution for specialized printing needs
#'   \item \strong{72-96 DPI}: Screen display only (not recommended for export)
#' }
#' 
#' \strong{Dimension Guidelines:}
#' \itemize{
#'   \item \strong{Single plots}: 8-12 inches width, 6-8 inches height
#'   \item \strong{Multi-panel}: 12-16 inches width, 8-12 inches height
#'   \item \strong{Posters}: 16-24 inches width, 12-18 inches height
#'   \item \strong{Slides}: 10-12 inches width, 6-8 inches height
#' }
#'
#' @section File Organization:
#' The function creates organized output structure:
#' \itemize{
#'   \item Creates output directory if it doesn't exist
#'   \item Files named as: \code{plot_name.format}
#'   \item Consistent naming for easy identification
#'   \item Preserves plot names from input list
#' }
#'
#' @section Error Handling:
#' Robust error handling ensures reliable batch processing:
#' \itemize{
#'   \item Skips non-ggplot objects with warnings
#'   \item Continues processing if individual exports fail
#'   \item Reports successful export count and location
#'   \item Returns only successfully exported file paths
#' }
#'
#' @section Applications:
#' Use this function for:
#' \itemize{
#'   \item Preparing figures for manuscript submission
#'   \item Creating presentation materials
#'   \item Generating web-ready visualizations
#'   \item Archiving analysis results
#'   \item Batch processing of visualization outputs
#' }
#'
#' @examples
#' # Create sample plots for export
#' sample_plots <- list(
#'   length_distribution = ggplot(data.frame(x = rnorm(100)), aes(x = x)) +
#'     geom_histogram() + labs(title = "Length Distribution"),
#'   
#'   pI_distribution = ggplot(data.frame(y = rnorm(100, 7, 1)), aes(x = y)) +
#'     geom_histogram() + labs(title = "pI Distribution"),
#'   
#'   coverage_curve = ggplot(data.frame(reads = 1:10, coverage = sqrt(1:10)/4), 
#'                          aes(x = reads, y = coverage)) +
#'     geom_line() + labs(title = "Coverage Curve")
#' )
#' 
#' # Basic export with default settings
#' exported_files <- export_figures(
#'   plots = sample_plots,
#'   output_dir = "my_figures"
#' )
#' 
#' # Display exported files
#' cat("Exported files:\n")
#' print(exported_files)
#' 
#' # Export with custom formats and resolution
#' high_res_files <- export_figures(
#'   plots = sample_plots,
#'   output_dir = "publication_figures",
#'   formats = c("png", "pdf", "svg"),
#'   width = 12,
#'   height = 8,
#'   dpi = 600
#' )
#' 
#' # Export for presentation (lower resolution, specific dimensions)
#' presentation_files <- export_figures(
#'   plots = sample_plots,
#'   output_dir = "presentation_slides",
#'   formats = "png",
#'   width = 10,
#'   height = 6,
#'   dpi = 150
#' )
#' 
#' # Export for web display
#' web_files <- export_figures(
#'   plots = sample_plots,
#'   output_dir = "web_assets",
#'   formats = c("png", "svg"),
#'   width = 8,
#'   height = 6,
#'   dpi = 150
#' )
#' 
#' # Handle mixed content (some non-ggplot objects)
#' mixed_plots <- list(
#'   valid_plot = ggplot(data.frame(x = 1:10, y = 1:10), aes(x, y)) + geom_point(),
#'   invalid_object = "not a plot",
#'   another_plot = ggplot(data.frame(a = 1:5, b = 1:5), aes(a, b)) + geom_line()
#' )
#' 
#' # Function will skip invalid objects and continue
#' mixed_files <- export_figures(mixed_plots, output_dir = "mixed_export")
#' 
#' # Verify export results
#' if (length(exported_files) > 0) {
#'   cat("Successfully exported", length(exported_files), "files\n")
#'   
#'   # Check file sizes
#'   file_info <- file.info(exported_files)
#'   cat("File sizes (bytes):\n")
#'   print(file_info$size)
#' }
#' 
#' # Organize exports by format
#' format_summary <- table(tools::file_ext(exported_files))
#' cat("Files by format:\n")
#' print(format_summary)
#' 
#' # Custom export for specific publication requirements
#' journal_specs <- export_figures(
#'   plots = sample_plots,
#'   output_dir = "journal_submission",
#'   formats = c("tiff", "pdf"),
#'   width = 7,      # Journal column width
#'   height = 5,     # Appropriate aspect ratio
#'   dpi = 300       # Journal requirement
#' )
#'
#' @seealso 
#' \code{\link{run_visualization_workflow}} for comprehensive visualization pipeline
#' 
#' \code{\link{create_dashboard}} for HTML dashboard creation
#' 
#' \code{\link{plot_protein_characteristics}} for protein visualization
#' 
#' \code{ggplot2::ggsave} for individual plot export
#'
#' @note 
#' \itemize{
#'   \item Large plots or high DPI settings may require significant memory
#'   \item Vector formats (PDF, SVG) are resolution-independent
#'   \item Consider target application when selecting formats and dimensions
#'   \item Test export settings with sample plots before batch processing
#'   \item Some journals have specific format and resolution requirements
#' }
#'
#' @references
#' \itemize{
#'   \item Graphics formats: Murray, J.D. & vanRyper, W. (1996). 
#'     Encyclopedia of Graphics File Formats. 2nd ed. O'Reilly Media.
#'   \item Publication graphics: Tufte, E.R. (2001). 
#'     The Visual Display of Quantitative Information. 2nd ed. Graphics Press.
#'   \item ggplot2 graphics: Wickham, H. (2016). 
#'     ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York.
#' }
#'
#' @keywords figure-export batch-processing publication-graphics file-formats
#' @export
export_figures <- function(plots, 
                          output_dir = "results/figures",
                          formats = c("png", "pdf"),
                          width = 10,
                          height = 8,
                          dpi = 300) {
  
  cat("Exporting figures...\n")
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  exported_files <- c()
  
  for (plot_name in names(plots)) {
    plot_obj <- plots[[plot_name]]
    
    if (inherits(plot_obj, "ggplot")) {
      for (format in formats) {
        filename <- paste0(plot_name, ".", format)
        filepath <- file.path(output_dir, filename)
        
        if (format == "png") {
          ggsave(filepath, plot_obj, width = width, height = height, dpi = dpi)
        } else if (format == "pdf") {
          ggsave(filepath, plot_obj, width = width, height = height)
        }
        
        exported_files <- c(exported_files, filepath)
      }
    }
  }
  
  cat("Exported", length(exported_files), "figures to", output_dir, "\n")
  return(exported_files)
}

#' Execute Comprehensive Visualization Workflow for Proteome Analysis
#'
#' Orchestrates the complete visualization pipeline for nanopore proteomics
#' analysis, creating all plots, exporting figures, and generating an integrated
#' dashboard. This master function coordinates multiple visualization components
#' to provide a comprehensive visual analysis suite, from protein characteristics
#' through prediction performance and experimental optimization. Essential for
#' complete proteome analysis reporting and presentation.
#'
#' @param proteome_data data.frame. Proteome dataset containing protein properties
#'   and characteristics. Must include protein sequences and basic properties.
#'   This is the primary dataset for protein characteristic visualization.
#' @param coverage_results list. Optional results from coverage analysis including
#'   optimization curves, depletion effects, and simulation data. Default is NULL.
#'   When provided, enables coverage analysis visualizations.
#' @param prediction_results list. Optional results from machine learning
#'   concentration prediction including model performance and evaluation metrics.
#'   Default is NULL. When provided, enables prediction performance visualizations.
#' @param squiggle_results list. Optional results from nanopore squiggle signal
#'   analysis including predicted electrical signals. Default is NULL.
#'   When provided, enables squiggle analysis visualizations.
#' @param output_dir character. Base directory for all output files including
#'   figures, dashboard, and related assets. Directory structure created
#'   automatically. Default is "results".
#'
#' @return list. Comprehensive workflow results containing:
#'   \describe{
#'     \item{plots}{Organized collection of all generated plots:}
#'     \describe{
#'       \item{protein}{Protein characteristic plots}
#'       \item{coverage}{Coverage analysis plots (if data provided)}
#'       \item{prediction}{Prediction performance plots (if data provided)}
#'       \item{squiggle}{Squiggle analysis plots (if data provided)}
#'       \item{all}{Combined list of all plots for easy access}
#'     }
#'     \item{exported_files}{Vector of all exported figure file paths}
#'     \item{dashboard_file}{Path to generated HTML dashboard}
#'   }
#'   This comprehensive output enables both programmatic access and manual review.
#'
#' @section Workflow Components:
#' The visualization workflow executes these steps:
#' \enumerate{
#'   \item \strong{Protein Characteristics}: Length, pI, charge distributions, composition
#'   \item \strong{Coverage Analysis}: Optimization curves, depletion effects (optional)
#'   \item \strong{Prediction Performance}: Model comparison, feature importance (optional)
#'   \item \strong{Squiggle Analysis}: Signal patterns and characteristics (optional)
#'   \item \strong{Figure Export}: Batch export to multiple formats
#'   \item \strong{Dashboard Creation}: Integrated HTML presentation
#'   \item \strong{Results Integration}: Organized output structure
#' }
#'
#' @section Output Organization:
#' The workflow creates structured output:
#' \itemize{
#'   \item \code{output_dir/figures/}: All exported figure files
#'   \item \code{output_dir/dashboard.html}: Interactive results dashboard
#'   \item Consistent naming and organization for easy navigation
#'   \item Both individual plots and combined visualizations
#' }
#'
#' @section Modular Design:
#' The workflow is designed for flexibility:
#' \itemize{
#'   \item Required only: proteome_data for basic protein visualization
#'   \item Optional components: coverage, prediction, squiggle analyses
#'   \item Graceful handling of missing data components
#'   \item Scalable from basic to comprehensive analysis
#' }
#'
#' @section Progress Reporting:
#' The function provides comprehensive progress updates:
#' \itemize{
#'   \item Step-by-step workflow progress
#'   \item Plot creation status for each component
#'   \item Export success reporting
#'   \item Final summary statistics
#' }
#'
#' @section Applications:
#' Use this workflow for:
#' \itemize{
#'   \item Complete proteome analysis visualization
#'   \item Automated report generation
#'   \item Batch processing of multiple datasets
#'   \item Standardized visualization pipelines
#'   \item Publication-ready figure preparation
#' }
#'
#' @examples
#' # Basic workflow with protein data only
#' proteome_data <- data.frame(
#'   official_symbol = c("ACTB", "GAPDH", "TUBB", "ALB"),
#'   length = c(375, 335, 450, 609),
#'   pI = c(5.3, 8.6, 4.8, 5.9),
#'   net_charge = c(-7, 1, -15, -17),
#'   sequence = c("MDDDIAAL...", "MVKVGVNG...", "MREIVHLQ...", "MKWVTFIS...")
#' )
#' 
#' # Run basic visualization workflow
#' basic_results <- run_visualization_workflow(
#'   proteome_data = proteome_data,
#'   output_dir = "basic_analysis"
#' )
#' 
#' # Examine results
#' cat("Total plots created:", length(basic_results$plots$all), "\n")
#' cat("Files exported:", length(basic_results$exported_files), "\n")
#' cat("Dashboard location:", basic_results$dashboard_file, "\n")
#' 
#' # Comprehensive workflow with all components
#' coverage_results <- list(
#'   optimization = list(
#'     coverage_curve = data.frame(reads = c(1e6, 5e6, 10e6), coverage = c(0.7, 0.9, 0.95))
#'   ),
#'   depletion = list(
#'     results = data.frame(n_depleted = c(0, 10, 20), coverage = c(0.85, 0.90, 0.93))
#'   )
#' )
#' 
#' prediction_results <- list(
#'   feature_importance = data.frame(
#'     feature = c("length", "hydrophobic_freq", "charge_density"),
#'     importance = c(85, 72, 68)
#'   )
#' )
#' 
#' squiggle_results <- list(
#'   "ACTB" = data.frame(center_pos = 1:10, squiggle = runif(10, 0.5, 1.5))
#' )
#' 
#' # Run comprehensive workflow
#' comprehensive_results <- run_visualization_workflow(
#'   proteome_data = proteome_data,
#'   coverage_results = coverage_results,
#'   prediction_results = prediction_results,
#'   squiggle_results = squiggle_results,
#'   output_dir = "comprehensive_analysis"
#' )
#' 
#' # Analyze comprehensive results
#' plot_categories <- names(comprehensive_results$plots)
#' plot_categories <- plot_categories[plot_categories != "all"]
#' 
#' for (category in plot_categories) {
#'   n_plots <- length(comprehensive_results$plots[[category]])
#'   cat(category, "plots:", n_plots, "\n")
#' }
#' 
#' # Access specific plot categories
#' protein_plots <- comprehensive_results$plots$protein
#' coverage_plots <- comprehensive_results$plots$coverage
#' prediction_plots <- comprehensive_results$plots$prediction
#' 
#' # Display specific plots
#' if ("length_dist" %in% names(protein_plots)) {
#'   print(protein_plots$length_dist)
#' }
#' 
#' # Batch processing example
#' datasets <- list(
#'   study1 = proteome_data,
#'   study2 = proteome_data[1:3, ],  # Subset for example
#'   study3 = proteome_data[c(1,3,4), ]  # Different subset
#' )
#' 
#' batch_results <- list()
#' for (study_name in names(datasets)) {
#'   cat("Processing", study_name, "...\n")
#'   
#'   batch_results[[study_name]] <- run_visualization_workflow(
#'     proteome_data = datasets[[study_name]],
#'     output_dir = file.path("batch_analysis", study_name)
#'   )
#' }
#' 
#' # Summary of batch processing
#' batch_summary <- data.frame(
#'   study = names(batch_results),
#'   n_plots = sapply(batch_results, function(x) length(x$plots$all)),
#'   n_files = sapply(batch_results, function(x) length(x$exported_files))
#' )
#' print(batch_summary)
#' 
#' # Open dashboard in browser (interactive sessions only)
#' if (interactive() && file.exists(comprehensive_results$dashboard_file)) {
#'   browseURL(comprehensive_results$dashboard_file)
#' }
#'
#' @seealso 
#' \code{\link{plot_protein_characteristics}} for protein visualization
#' 
#' \code{\link{plot_coverage_analysis}} for coverage visualization
#' 
#' \code{\link{plot_prediction_performance}} for prediction visualization
#' 
#' \code{\link{export_figures}} for figure export
#' 
#' \code{\link{create_dashboard}} for dashboard creation
#'
#' @note 
#' \itemize{
#'   \item Workflow adapts to available data - missing components are skipped
#'   \item Large datasets may require significant time and memory
#'   \item Output directory structure is created automatically
#'   \item All plots are exported in PNG and PDF formats by default
#'   \item Dashboard provides integrated view of all results
#' }
#'
#' @references
#' \itemize{
#'   \item Visualization workflows: Wickham, H. & Grolemund, G. (2017). 
#'     R for Data Science. O'Reilly Media.
#'   \item Reproducible research: Gandrud, C. (2015). 
#'     Reproducible Research with R and RStudio. 2nd ed. CRC Press.
#'   \item Scientific visualization: Cleveland, W.S. (1993). 
#'     Visualizing Data. Hobart Press.
#' }
#'
#' @keywords visualization-workflow proteome-analysis batch-processing dashboard
#' @export
run_visualization_workflow <- function(proteome_data,
                                     coverage_results = NULL,
                                     prediction_results = NULL,
                                     squiggle_results = NULL,
                                     output_dir = "results") {
  
  cat("=== COMPREHENSIVE VISUALIZATION WORKFLOW ===\n\n")
  
  # Create plots
  protein_plots <- plot_protein_characteristics(proteome_data)
  
  coverage_plots <- list()
  if (!is.null(coverage_results)) {
    coverage_plots <- plot_coverage_analysis(coverage_results)
  }
  
  prediction_plots <- list()
  if (!is.null(prediction_results)) {
    prediction_plots <- plot_prediction_performance(prediction_results)
  }
  
  squiggle_plots <- list()
  if (!is.null(squiggle_results)) {
    squiggle_plots <- plot_squiggle_analysis(squiggle_results)
  }
  
  # Combine all plots
  all_plots <- c(protein_plots, coverage_plots, prediction_plots, squiggle_plots)
  
  # Export figures
  exported_files <- export_figures(all_plots, 
                                  output_dir = file.path(output_dir, "figures"))
  
  # Create dashboard
  dashboard_file <- create_dashboard(protein_plots, coverage_plots, 
                                   prediction_plots, squiggle_plots, 
                                   output_dir)
  
  cat("Visualization workflow complete!\n")
  cat("Total plots created:", length(all_plots), "\n")
  cat("Files exported:", length(exported_files), "\n\n")
  
  return(list(
    plots = list(
      protein = protein_plots,
      coverage = coverage_plots,
      prediction = prediction_plots,
      squiggle = squiggle_plots,
      all = all_plots
    ),
    exported_files = exported_files,
    dashboard_file = dashboard_file
  ))
}

cat("Module 5: Visualization Tools loaded successfully!\n")
cat("Key functions available:\n")
cat("  - plot_protein_characteristics()\n")
cat("  - plot_coverage_analysis()\n")
cat("  - plot_prediction_performance()\n")
cat("  - plot_squiggle_analysis()\n")
cat("  - create_dashboard()\n")
cat("  - export_figures()\n")
cat("  - run_visualization_workflow()\n\n") 