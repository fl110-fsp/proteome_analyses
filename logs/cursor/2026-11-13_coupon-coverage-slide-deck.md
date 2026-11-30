# Coupon coverage slide deck

## Strategy (approved)

- Goal: 4-slide science deck for information sharing on how many nanopore reads are needed for X% proteome coverage.
- Audience: personal archive, framed as a science presentation.
- Approach: classical unequal-probability coupon collector / exact expected coverage from Beck, plasma (blood), and CCLE median line. Numbers only from `results/coupon_collector_compare/`. ID-aware nanosim thinning left out of the main four (appendix candidate only).
- Alternatives dropped: swapping slide 4 for ID-aware caveat; including CCLE lineage facets in the main deck.
- Template: `/home/ec2-user/ppt_template/ppt_template.pptx` (copy, then clear example slides via python-pptx internal `_sldIdLst` / `drop_rel`; no public delete API).
- Output: `docs/2026-11-13_nanopore_reads_for_proteome_coverage.pptx`.
- Figures: regenerated at placeholder size under `docs/deck_coupon_coverage_figures/` (new paths only).
- Dependency: `python-pptx` installed for user site (`~/.local`) and project `.venv`.

### Approved outline

1. Title Slide Light — How many nanopore reads buy proteome coverage?
2. Callout box (purple) — Executive summary: abundance skew sets coverage; key numbers at 1e6 and E[T].
3. Title Content Image — Coverage vs read depth figure + grid landmarks.
4. Title and Two Content — Depth table claim + expected-reads bar for complete coverage.

## Closing

- Built: `docs/2026-11-13_nanopore_reads_for_proteome_coverage.pptx` (4 slides).
- Figures: `docs/deck_coupon_coverage_figures/coverage_vs_depth.png`, `docs/deck_coupon_coverage_figures/expected_reads_complete.png` (placeholder-sized, 600 dpi, new paths).
- Builder: `code/slides/build_coupon_coverage_deck.py`.
- Tests: `tests/test_build_coupon_coverage_deck.py` (synthetic fixtures); `MPLBACKEND=Agg pytest tests/` → 5 passed.
- Slide 4 layout: Title Content Image (approved alternative to Title and Two Content) so the E[T] bar uses a real picture placeholder.
- Dependency: `python-pptx` 1.0.2 via `pip install --user` and project `.venv`.
- Visual check: no LibreOffice/soffice on the machine; deck verified programmatically (slide count, layouts, filled placeholders, notes sections, embedded image relationships). Template file untouched.
- Open question: whether to add appendix slides for CCLE lineage spread or ID-aware nanosim thinning later.
