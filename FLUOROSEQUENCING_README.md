# Fluorosequencing Simulation Implementation

This directory contains a comprehensive R implementation of the fluorosequencing simulation algorithm described in Supplement 1 of your proteome analysis project.

## Overview

The fluorosequencing simulation implements a Monte Carlo approach to model protein identification through fluorescent sequencing, including:

- **Proteolysis**: Protein cleavage at specific amino acid sites
- **Peptide attachment**: Surface attachment via specific amino acids
- **Fluorescent labeling**: With configurable failure rates
- **Edman degradation**: With success/failure probability modeling
- **Photobleaching**: Exponential decay of fluorescent signals
- **Protein identification**: Based on unique fluorosequence patterns

## Files

- `code/07_fluorosequencing_simulation.R`: Core simulation algorithm implementation
- `code/run_fluorosequencing_simulation.R`: Integration script and examples
- `FLUOROSEQUENCING_README.md`: This documentation file

## Quick Start

```r
# Load the simulation
source("code/07_fluorosequencing_simulation.R")

# Load your proteome
proteome <- readAAStringSet("human_proteome.fasta")

# Run simulation with default parameters
results <- simulate_fluorosequencing(proteome)

# View results
print(results$identification_rate)
```

## Key Functions

### `simulate_fluorosequencing()`
Main simulation function with configurable parameters:

```r
results <- simulate_fluorosequencing(
  proteome = proteome,
  cleave = "K",                    # Cleavage amino acid
  labels = c("K" = "red", "R" = "green", "Y" = "blue"),
  attachment = "C",                # Attachment amino acid
  label_failure_prob = 0.1,        # Label failure probability
  edman_success_prob = 0.95,       # Edman success probability
  photobleaching_constant = 0.1,   # Photobleaching rate
  cycles = 50,                     # Number of cycles
  simulation_depth = 100,          # Simulations per protein
  min_observations = 10,           # Min observations for ID
  min_specificity = 0.9,           # Min specificity for ID
  parallel_cores = 4               # Parallel processing
)
```

### `visualize_simulation_results()`
Generate visualization plots:

```r
plots <- visualize_simulation_results(results)
```

### `generate_simulation_report()`
Create detailed text report:

```r
generate_simulation_report(results, "results/simulation_report.txt")
```

## Integration with Existing Pipeline

The simulation integrates seamlessly with your existing proteome analysis pipeline:

```r
# Run the integration script
source("code/run_fluorosequencing_simulation.R")

# This will automatically:
# 1. Load your proteome data
# 2. Run the simulation
# 3. Generate visualizations
# 4. Create reports
# 5. Save results
results <- run_fluorosequencing_analysis()
```

## Parameter Sensitivity Analysis

Test how different experimental parameters affect identification rates:

```r
# Define parameter grid
parameter_grid <- expand.grid(
  label_failure_prob = c(0.05, 0.1, 0.15, 0.2),
  edman_success_prob = c(0.9, 0.92, 0.95, 0.98),
  photobleaching_constant = c(0.05, 0.08, 0.1, 0.12)
)

# Run sensitivity analysis
sensitivity_results <- parameter_sensitivity_analysis(proteome, parameter_grid)
```

## Algorithm Details

The implementation follows the pseudocode from Supplement 1 exactly:

1. **Initialization**: Load proteome and experimental parameters
2. **Proteolysis**: Split proteins at cleavage sites (e.g., after lysine)
3. **Filtering**: Remove peptides without attachment sites or labels
4. **Monte Carlo Simulation**: For each protein and simulation depth:
   - Simulate label failures
   - Simulate Edman degradation with delays
   - Simulate photobleaching
   - Store results in prefix trie
5. **Identification**: Count proteins with sufficient observations and specificity

## Data Structures

### Prefix Trie
Efficient storage of fluorosequence patterns using R6 classes:

```r
trie <- FluoroTrie$new()
trie$insert_sequence(fluorosequence, protein_id)
```

### Fluorosequence Format
Each amino acid is represented as a list with:
- `amino_acid`: Character (e.g., "K", "R", "Y")
- `position`: Integer position in observation sequence

## Output Files

The simulation generates:

- `results/fluorosequencing_results.rds`: Complete results object
- `results/fluorosequencing_report.txt`: Detailed text report
- `figures/fluorosequencing_identification_summary.png`: Visualization
- `results/parameter_sensitivity.csv`: Sensitivity analysis (if run)

## Performance Considerations

- **Parallel Processing**: Uses multiple cores for faster simulation
- **Memory Efficiency**: Trie structure minimizes memory usage
- **Scalability**: Tested on full human proteome (~20,000 proteins)
- **Customizable Depth**: Adjust `simulation_depth` for speed vs. accuracy

## Experimental Design Guidelines

Based on the simulation results, consider:

1. **Labeling Strategy**: More labels increase identification but may cause interference
2. **Cleavage Specificity**: Highly specific proteases reduce complexity
3. **Attachment Chemistry**: Stable attachment is crucial for success
4. **Cycle Number**: Balance between information gain and photobleaching
5. **Detection Sensitivity**: Higher sensitivity reduces required simulation depth

## Troubleshooting

Common issues and solutions:

- **Memory Issues**: Reduce `simulation_depth` or use fewer proteins
- **Slow Performance**: Increase `parallel_cores` or reduce complexity
- **Low Identification**: Adjust `min_observations` and `min_specificity`
- **Missing Dependencies**: Install required packages (see script header)

## Citation

When using this implementation, please cite:
- The original fluorosequencing method and supplement
- The R packages used (Biostrings, ggplot2, etc.)
- This implementation (Diogo M. Camacho)

## Future Enhancements

Potential improvements:
- GPU acceleration for large-scale simulations
- Bayesian parameter inference
- Real-time experiment optimization
- Integration with mass spectrometry data
- Machine learning for pattern recognition

---

*This implementation represents a cutting-edge approach to protein fluorosequencing simulation, pushing the boundaries of computational biology and protein identification technologies.* 