# CCLE quantitative proteomics: normalization of `protein_quant_current_normalized.csv`

Local file: [`data/protein_quant_current_normalized.csv`](../data/protein_quant_current_normalized.csv)

Primary project page: [Gygi Lab — Quantitative Proteomics of the Cancer Cell Line Encyclopedia](https://gygi.hms.harvard.edu/publications/ccle.html)

## What this file is

Normalized protein-level TMT quantification for CCLE cell lines from Nusinow et al., *Cell* (2020). The Gygi lab page hosts the same normalized tables that appear as manuscript supplements (and as DepMap “Proteomics” release assets under this filename).

In this copy of the CSV:

- ~12,755 protein rows
- Metadata columns: `Protein_Id`, `Gene_Symbol`, `Description`, `Group_ID`, `Uniprot`, `Uniprot_Acc`
- 42 `TenPx##_Peptides` columns (peptide counts per ten-plex)
- 378 sample columns named `{CELL_LINE}_{LINEAGE}_TenPx##`

Sample names encode which of the 42 TMT10-plex batches the line was run in. Bridge (common) channels are **not** present in the normalized matrix.

## Experimental design (context for normalization)

- Multiplex format: TMT10-plex.
- Per plex: **9 biological samples + 1 bridge channel** used to connect plexes.
- Scale reported by the authors: 375 cell lines, average of >9,000 proteins quantified per experiment, 42 multiplex experiments.
- Loading was on an approximately equal **total protein** basis (not equal cell number). Downstream interpretation must keep that in mind.
- Quantitation used SPS-MS3 reporter ions (signal-to-noise), not MS2-only reporters.

Bridge composition (STAR Methods, Nusinow et al. 2020): a pooled lysate from  
NCIH446, DMS79, NCIH460, DMS53, NCIH69, HCC1954, CAMA1, KYSE180, NMCG1, UACC257, and AU565,  
prepared in bulk, aliquoted, and labeled with the TMT 131 channel in each plex.

The companion guide notes that a small number of cell lines appear more than once in the matrix and correlate poorly between those technical placements. If only one copy is kept, the guide recommends the replicate with the best RNA–protein correlation:  
`SW948_LARGE_INTESTINE_TenPx20`, `CAL120_BREAST_TenPx28`, `HCT15_LARGE_INTESTINE_TenPx18`.

## Normalization protocol (what the values are)

Source for the procedure: STAR Methods section “Mass Spectrometry Data Quantification and Normalization” in Nusinow et al., *Cell* 180:387–402.e16 (2020). Design rationale and rejected alternatives are expanded in Nusinow & Gygi, *bioRxiv* (2020), “A Guide to the Quantitative Proteomic Profiles of the Cancer Cell Line Encyclopedia” ([doi:10.1101/2020.02.03.932384](https://doi.org/10.1101/2020.02.03.932384)).

### Stepwise procedure

1. **Extract TMT reporter signal-to-noise** from MS3 scans and pair them with MS2 peptide identifications.

2. **Filter peptides** before protein roll-up:
   - summed signal-to-noise across all 10 TMT channels ≥ 200
   - isolation specificity in the MS1 isolation window ≥ 0.5

3. **Sum filtered peptide TMT values to proteins**  
   This yields non-normalized protein quantities within each ten-plex.

4. **Sample-loading normalization within each ten-plex**  
   Adjust summed protein quantities so that total loading is equal across the ten channels in that plex (column sum / mean style equalization of protein totals).  
   The guide reports that median-based loading correction removed more batch effect but also removed tissue biology; sum/mean loading correction was preferred for CCLE.

5. **log2-transform** the loading-adjusted protein quantities.

6. **Bridge ratio**  
   Within each ten-plex and protein, subtract the bridge-channel value from each sample value.  
   Result: log2 ratios to the bridge. Bridge columns become 0 and are removed from the released matrix.

7. **Per-protein, per-plex mean centering**  
   Within each ten-plex, center each protein’s nine sample values so their mean is 0.  
   Purpose: remove residual plex-wide shifts attributed to bridge measurement error (systematic up/down of all samples in one plex for a protein).

8. **Join ten-plexes by protein identification** to form the full sample-by-protein table.

No imputation was applied. Missing values remain missing.

### What a matrix entry means

- Closest interpretation: **log2 ratio to the plex bridge**, after a small mean-centering adjustment within that plex.
- Values are **relative within a protein** (compare the same protein across cell lines).
- They are **not absolute abundances** and are **not z-scores**. Comparing different proteins’ raw values to each other as if they shared a common absolute scale is not meaningful without an additional standardization step you define yourself.
- Because loading was by total protein, differences reflect proteome composition per unit protein mass, not molecules per cell.

## Alternatives the authors rejected (useful for not redoing bad steps)

From the guide preprint:

- **Quantile normalization** after loading adjustment produced strong batch clustering and destroyed tissue coherency; not used.
- **ComBat** looked good on global batch/tissue diagnostics but transformed individual proteins in ways that were hard to interpret; not used for the released matrix.
- **Median loading correction** reduced batch more than sum/mean but also reduced tissue signal; sum/mean preferred here.
- **Median centering per protein per plex** performed worse than mean centering on their diagnostics for this 9-sample-per-plex design.

Diagnostics used to choose the final scheme included biological-replicate correlation, RNA–protein correlation, linear models for batch vs tissue effects, and hierarchical-clustering tissue/batch purity.

## Non-normalized companion file

For analyses that need **within-sample relative abundances** (for example coupon-collector sampling probabilities), use:

[`data/summed_sn_non_normalized_v1.1.csv`](../data/summed_sn_non_normalized_v1.1.csv)  
Downloaded from https://gygi.hms.harvard.edu/data/ccle/summed_sn_non_normalized_v1.1.csv.gz

That table retains summed peptide TMT signal-to-noise, including `bridge_TenPx*` channels, before bridge-ratio and mean-centering. Coupon-collector methods for this file are in [`docs/coupon_collector_three_datasets.md`](coupon_collector_three_datasets.md).

## Practical notes for this repository

- Prefer `Protein_Id` (UniProt isoform-aware ID used by the authors) when uniqueness matters; one `Gene_Symbol` can map to multiple `Protein_Id` rows.
- For analyses that need complete matrices (for example PCA), the authors subset to proteins quantified in every sample.
- For correlations across lines, they used pairwise-complete observations and required a minimum number of overlapping measurements.
- Do not treat these values as interchangeable with Beck copies-per-cell or blood concentration tables in this repo without an explicit conversion model. Those are different abundance semantics.

## References

1. Nusinow, D.P. et al. (2020). Quantitative Proteomics of the Cancer Cell Line Encyclopedia. *Cell* 180, 387–402.e16.  
   Project page: https://gygi.hms.harvard.edu/publications/ccle.html  
   PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7339254/

2. Nusinow, D.P. & Gygi, S.P. (2020). A Guide to the Quantitative Proteomic Profiles of the Cancer Cell Line Encyclopedia. *bioRxiv*. https://doi.org/10.1101/2020.02.03.932384
