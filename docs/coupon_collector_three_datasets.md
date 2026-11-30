# Coupon-collector methods: Beck, blood, and CCLE

This note describes how sampling probabilities and coupon-collector statistics were computed for the three abundance resources in this repository, and how they are compared.

Code: [`code/coupon_squiggle_sim/run_coupon_comparison.py`](../code/coupon_squiggle_sim/run_coupon_comparison.py)  
Outputs: `results/coupon_collector_compare/`, `figures/coupon_collector_compare/`

## Scientific question

Under abundance-proportional sampling with replacement, how many reads `N` are expected before every protein in the measured universe has been seen at least once, and what fraction of that universe is expected to be seen at fixed depths?

This is the classical unequal-probability coupon collector / coverage problem. It does **not** model nanopore identification error. Identification-aware thinning is handled separately in the squiggle simulation pipeline.

## Shared estimators

Let \(p_i > 0\) be the sampling probability of protein \(i\), with \(\sum_i p_i = 1\).

1. **Harmonic coupon-collector expectation** (same method option as in [`code/coupon_collector_analysis.R`](../code/coupon_collector_analysis.R)):

\[
\mathbb{E}[T] = \sum_i \frac{1}{p_i}
\]

2. **Exact expected coverage at depth \(N\)** (same construction as `estimate_coverage_given_reads` exact method in [`code/03_coverage_analysis.R`](../code/03_coverage_analysis.R)):

\[
\mathbb{E}[\text{proteins seen}] = \sum_i \bigl(1 - (1-p_i)^N\bigr),
\quad
\text{coverage fraction} = \frac{\mathbb{E}[\text{proteins seen}]}{n}
\]

Fixed depth grid used for all three datasets:

`N ∈ {1e3, 1e4, 1e5, 1e6, 1e7, 1e9}`

Implementation: [`code/coupon_squiggle_sim/coupon_stats.py`](../code/coupon_squiggle_sim/coupon_stats.py).

## Dataset-specific probability construction

### Beck (cell-line copies per cell)

- File: [`data/CALC-msb201182-sup-0002.xlsx`](../data/CALC-msb201182-sup-0002.xlsx), sheet `Copies per cell`
- Cleaning matches [`code/beck_data_analysis.R`](../code/beck_data_analysis.R): strip `>` from copy counts; missing copies set to 500
- Universe: all rows with positive copies after cleaning
- \(p_i = c_i / \sum_j c_j\) where \(c_i\) is copies per cell

This is a single abundance distribution (one “sample type”).

### Blood (plasma concentration)

- File: [`data/blood_ms_concentration.xlsx`](../data/blood_ms_concentration.xlsx)
- Universe: rows with finite, positive `Conc [pg/L]` (or equivalently named concentration column)
- \(p_i = C_i / \sum_j C_j\)

Also a single abundance distribution.

### CCLE non-normalized TMT summed signal-to-noise

- File: [`data/summed_sn_non_normalized_v1.1.csv`](../data/summed_sn_non_normalized_v1.1.csv)  
  Source: https://gygi.hms.harvard.edu/data/ccle/summed_sn_non_normalized_v1.1.csv.gz  
  Described on https://gygi.hms.harvard.edu/publications/ccle.html and in [`docs/ccle_proteomics_normalization.md`](ccle_proteomics_normalization.md)

Why this file (not `protein_quant_current_normalized.csv`):

- Normalized CCLE values are log2 bridge ratios with per-plex mean centering. They are **not** comparable across proteins within a cell line and cannot define \(p_i\).
- Non-normalized columns are summed peptide TMT reporter signal-to-noise per protein per channel. Within one cell-line channel, positive values can be treated as relative abundances for sampling fractions after loading-style renormalization by the column sum.

Per cell-line procedure:

1. Exclude `bridge_TenPx*` columns (bridge is a normalization channel, not a biological sample for this analysis).
2. For each biological sample column, keep proteins with finite S/N \(> 0\).
3. Set \(p_i = x_i / \sum_j x_j\) using those positive values only.
4. Compute \(\mathbb{E}[T]\) and the coverage grid for that line.

Primary CCLE summary for cross-dataset comparison: **median across cell lines** of \(\mathbb{E}[T]\) and of coverage at each \(N\), with IQR shown on plots. Per-line tables are retained so the spread across CCLE can be inspected.

Cell-line panel plots (CCLE only):

- `figures/coupon_collector_compare/ccle_coverage_by_lineage_facets.png`: one facet per tissue lineage; thin blue curves are individual cell lines; red is the lineage median coverage curve.
- `figures/coupon_collector_compare/ccle_expected_reads_by_lineage.png`: per-line \(\mathbb{E}[T]\) strip/box by lineage.
- Annotated table: `results/coupon_collector_compare/ccle_per_line_coupon_annotated.csv` (`cell_line`, `lineage`).

Notes:

- Missing or zero S/N proteins are outside that line’s sampling universe (they do not enter \(n\) or \(p_i\)).
- Within-column fractions already remove overall loading scale for that channel; no bridge subtraction or mean-centering is applied (those steps would destroy cross-protein abundance meaning).
- Peptide-count columns (`TenPx*.Peptides`) are not used as abundances.

## Comparison protocol

1. Compute Beck and blood summaries (one row each).
2. Compute CCLE per-line summaries; aggregate to `ccle_median_line`.
3. Plot coverage fraction vs the shared read grid for the three summaries; overlay CCLE IQR across lines.
4. Plot \(\mathbb{E}[T]\) (log scale) and protein-universe sizes side by side.

No UniProt FASTA filter is applied in this comparison, so Beck/blood \(n\) can differ from the FASTA-mapped counts used in the nanosim squiggle pipeline.

## What is intentionally out of scope

- Nanopore capture bias, translocation failure, or identification error
- Treating normalized CCLE ratios as abundances
- Imputing missing CCLE proteins
- Converting TMT S/N into copies per cell or pg/L absolute units
