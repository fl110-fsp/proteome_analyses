# Hybrid device coupon bounds

## Strategy (2026-11-30)

### Goal

Map Beck / plasma / CCLE abundance coupon-collector read budgets onto a Tilde hybrid device (solid-state membrane + protein pore) event capacity, including a simple outer failure model, and place nanosim v10.4 ID-aware coverage on the same capacity axis for Beck and blood.

### Approach agreed

1. Outer yield (not inside nanosim):

   `N_success = I_ok * n_pores * (1 - d) * (1 - c) * E`

   with user-set intervals: clog `c` in [0.01, 0.10], events per pore `E` in [20, 100], failed-experiment rate `f` in [0.01, 0.05], dead-pore fraction `d` in [0.05, 0.30]. Pore counts: 100, 1e3, 1e4, 1e6. Scenarios: optimistic / midpoint / pessimistic corners.

2. Part A: classical unequal-probability coupon (existing estimators) × device capacity for Beck, blood, and CCLE median line.

3. Part B: re-run Beck/blood ID pipeline on nanosim **v10.4** into new result trees (`coupon_squiggle_sim_v104/`), then join ID-aware coverage at device `N_success`.

### Alternatives dropped

- Putting clogging / capture inside nanosim (simulator only emits successful events; continuous-trace mode is out of scope upstream).
- Full factorial of all interval endpoints (corners + midpoint are enough for bounds).
- ID simulation for all CCLE lines (cost; classical + device only for CCLE this pass).
- Absolute unit conversion across copies/cell, pg/L, and TMT S/N.

### Parameter ownership

All failure intervals and pore counts: user (2026-11-30). Coupon estimators and Beck missing-copy fill of 500: existing project. nanosim version: v10.4 per plan.

### Files planned

- `code/coupon_squiggle_sim/device_yield.py`
- `code/coupon_squiggle_sim/run_hybrid_device_coupon.py`
- `code/coupon_squiggle_sim/simulate_events.py` / `run_analysis.py` (v10.4 default, new output roots)
- `tests/test_device_yield.py`, `tests/test_simulate_events_version.py`
- Outputs: `results/hybrid_device_coupon/`, `figures/hybrid_device_coupon/`, `results/coupon_squiggle_sim_v104/`

### Open questions

- Whether clogging should later mean mid-run partial yield instead of zeroing a fraction of live pores.
- Whether a denser pore or parameter sweep is needed after first bounds.

## Closing (2026-11-30)

### Done

- Outer yield module and scenarios in `code/coupon_squiggle_sim/device_yield.py`.
- Part A driver `run_hybrid_device_coupon.py` → `results/hybrid_device_coupon/`, `figures/hybrid_device_coupon/`.
- Part B: Beck/blood nanosim **v10.4** → `results/coupon_squiggle_sim_v104/` (prior v10.3 tree untouched). Defaults in `simulate_events.py` / `run_analysis.py` now v10.4.
- ID join via `--join-id` → `coverage_at_device_capacity_with_id.csv` and per-dataset figure `stat_vs_id_coverage_midpoint_by_dataset.png`.

### Tests

`python3 -m pytest tests/` → 20 passed.

### Key numbers (from results files)

- Midpoint capacity at 1M pores: 4.537e7 successful events.
- Optimistic / pessimistic at 1M pores: 9.311e7 / 1.197e7.
- Statistical coverage at midpoint 1M pores: beck ≈ 1.0, blood ≈ 0.683, ccle_median_line ≈ 1.0.
- log10(E[T] / midpoint 1M capacity): beck ≈ 2.10, blood ≈ 4.28, ccle ≈ 1.60 (complete-collection gap; partial coverage is much closer).
- Pores needed (midpoint) for 90% statistical coverage: beck ≈ 5.2e4 (within 1M), blood ≈ 1.07e7 (above 1M), ccle representative ≈ 5.2e3.
- v10.4 nearest-centroid ID accuracy ≈ 0.0026 (beck and blood); ID-aware coverage at midpoint 1M pores ≈ 0.021 (beck) and ≈ 0.010 (blood).

### Memory

Part B estimate ~6.9 GB peak vs ~58 GB available (~12%); run completed (beck 145460 events, blood 85380).

### Open questions remaining

- Clogging as mid-run partial yield vs zeroing a live-pore fraction.
- Better protein ID than nearest-centroid (current ID layer dominates the device bound).
- Whether plasma 90% coverage justifies >1M pores or a different sampling strategy.

## Update: add 100k pores (2026-11-30)

User asked to include 100,000 pores for completeness. `PORE_COUNTS` is now `(100, 1e3, 1e4, 1e5, 1e6)`. New outputs under `results/hybrid_device_coupon_100k_grid/` and `figures/hybrid_device_coupon_100k_grid/` (prior `hybrid_device_coupon/` left unchanged).

## Update: events = reads comparison plot (2026-11-30)

Clarified that successful events and coupon reads are the same sampling count under the outer model. Added `coverage_vs_reads_stat_vs_id.png` / `.csv`: statistical vs nanosim ID-aware coverage vs that shared x-axis, with grey vertical lines at midpoint device capacities. CLI: `run_hybrid_device_coupon --plot-reads`.

## Update: relate abundance rank to pore coverage (2026-11-30)

Clarified that `coverage_beck_blood_ccle.png` (x = reads) and `coverage_vs_pores_midpoint.png` (x = pores) share the same coupon coverage math; midpoint maps pores→events by ~45.4 events/pore. Added `figures/protein_abundance_ranks/abundance_rank_vs_detection_by_pores.png`: P(seen) vs abundance rank at each midpoint pore capacity.

## Update: protein-level most-to-least ranks (2026-11-30)

Added abundance rank tables/plots under `results/protein_abundance_ranks/` and `figures/protein_abundance_ranks/`: Beck, plasma, CCLE median (median positive S/N across lines), CCLE per-line top/bottom 25, and lineage-faceted curves (one curve per cell line). IDs left as in source tables (no Entrez remap). Module: `code/coupon_squiggle_sim/protein_ranks.py`.

## Update: coverage vs pores with outer-model bands (2026-11-30)

Added `figures/hybrid_device_coupon_100k_grid/coverage_vs_pores_outer_model_bands.png`: midpoint coverage line per dataset with fill between optimistic and pessimistic outer-model scenarios (same pore grid).

## Update: CCLE per-line at midpoint (2026-11-30)

User asked whether ~10k pores ≈ 90% CCLE coverage, and for a per-line breakdown. Under midpoint specs, 10k pores → ~4.54e5 events; median coverage across 378 lines ≈ 0.954 (IQR ~0.946–0.961); min ≈ 0.929; all lines ≥ 0.90. Tables: `ccle_per_line_coverage_midpoint.csv`, `ccle_lineage_coverage_midpoint.csv`. Figures: per-line hist at 10k, by-lineage box at 10k, per-line curves vs pores.

## Approved slide deck outline (2026-11-30)

- Audience: personal archive (myself).
- Purpose: logging of hybrid-device coupon results.
- Length: 8 main slides + 3 appendix (keep appendix).
- Logs used: this file. Prior deck log only for template/builder pattern.
- Builder: `code/slides/build_hybrid_device_deck.py`.
- Output: `docs/2026-11-30_hybrid_device_coupon_bounds_v3.pptx`; figures under `docs/deck_hybrid_device_figures_v3/`.
- Main: title; exec callout; coverage vs pores with bands; pores↔reads mapping; CCLE at 10k; abundance-rank detection; ID-aware nanosim; next decision.
- Appendix: protein ranks; CCLE lineage coverage/ranks; E[T] gap vs device.
- Built 11 slides; `verify_deck` OK; tests `tests/test_build_hybrid_device_deck.py` passed. No LibreOffice on machine for visual PNG render of slides; programmatic placeholder/notes checks only.
- Incomplete earlier copies (`..._bounds.pptx`, `..._v2.pptx`, `deck_hybrid_device_figures/`) left in place unused.
