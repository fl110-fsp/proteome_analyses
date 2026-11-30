"""Tests for the coupon-coverage slide deck builder.

Fixtures are obviously synthetic (toy coverages and read counts), not real
Beck / plasma / CCLE values.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from code.slides.build_coupon_coverage_deck import (
    build_deck,
    coverage_at,
    expected_reads,
    fmt_pct,
    fmt_reads,
    load_summaries,
    plot_coverage_vs_depth,
    plot_expected_reads_bar,
    verify_deck,
)

TEMPLATE = Path.home() / "ppt_template" / "ppt_template.pptx"


def _synthetic_summary() -> pd.DataFrame:
    # Deliberately fake fractions and protein counts for tests only.
    return pd.DataFrame(
        [
            {
                "dataset": "beck",
                "n_proteins": 11.0,
                "expected_reads": 1.11e6,
                "cov_1000": 0.11,
                "cov_10000": 0.21,
                "cov_100000": 0.31,
                "cov_1000000": 0.41,
                "cov_10000000": 0.51,
                "cov_1000000000": 0.61,
            },
            {
                "dataset": "blood",
                "n_proteins": 22.0,
                "expected_reads": 2.22e12,
                "cov_1000": 0.12,
                "cov_10000": 0.22,
                "cov_100000": 0.32,
                "cov_1000000": 0.42,
                "cov_10000000": 0.52,
                "cov_1000000000": 0.62,
            },
            {
                "dataset": "ccle_median_line",
                "n_proteins": 33.0,
                "expected_reads": 3.33e9,
                "cov_1000": 0.13,
                "cov_10000": 0.23,
                "cov_100000": 0.33,
                "cov_1000000": 0.43,
                "cov_10000000": 0.53,
                "cov_1000000000": 0.63,
            },
        ]
    )


def _synthetic_coverage_long() -> pd.DataFrame:
    rows = []
    for dataset, base in [("beck", 0.11), ("blood", 0.12), ("ccle_median_line", 0.13)]:
        for i, n in enumerate([1_000, 10_000, 100_000, 1_000_000, 10_000_000, 1_000_000_000]):
            rows.append(
                {
                    "dataset": dataset,
                    "n_reads": n,
                    "coverage_fraction": base + 0.1 * i,
                    "expected_proteins_seen": 1.0 + i,
                    "n_proteins": 10.0,
                }
            )
    return pd.DataFrame(rows)


@pytest.fixture
def synthetic_csvs(tmp_path: Path) -> tuple[Path, Path]:
    summary = tmp_path / "synthetic_summary.csv"
    coverage = tmp_path / "synthetic_coverage_long.csv"
    _synthetic_summary().to_csv(summary, index=False)
    _synthetic_coverage_long().to_csv(coverage, index=False)
    return summary, coverage


def test_fmt_helpers():
    assert fmt_pct(0.7673713103137318) == "77%"
    assert fmt_pct(0.9824166559567307, 1) == "98.2%"
    assert fmt_reads(1.7957877544572935e9) == "1.80e9"
    assert fmt_reads(8.598699254929805e11) == "8.60e11"
    assert fmt_reads(2.22e12) == "2.22e12"


def test_load_and_lookup(synthetic_csvs):
    summary_csv, coverage_csv = synthetic_csvs
    summary, coverage = load_summaries(summary_csv, coverage_csv)
    assert coverage_at(summary, "beck", 1_000_000) == pytest.approx(0.41)
    assert expected_reads(summary, "blood") == pytest.approx(2.22e12)
    assert len(coverage) == 18


def test_load_missing_column_fails(tmp_path: Path):
    bad = tmp_path / "bad.csv"
    pd.DataFrame({"dataset": ["beck"], "n_proteins": [1]}).to_csv(bad, index=False)
    cov = tmp_path / "cov.csv"
    _synthetic_coverage_long().to_csv(cov, index=False)
    with pytest.raises(ValueError, match="missing columns"):
        load_summaries(bad, cov)


def test_plot_helpers_write_new_paths(tmp_path: Path, synthetic_csvs):
    summary_csv, coverage_csv = synthetic_csvs
    summary, coverage = load_summaries(summary_csv, coverage_csv)
    cov_png = tmp_path / "coverage.png"
    et_png = tmp_path / "expected.png"
    plot_coverage_vs_depth(coverage, cov_png, figsize=(5.8, 5.0))
    plot_expected_reads_bar(summary, et_png, figsize=(5.8, 5.0))
    assert cov_png.is_file() and cov_png.stat().st_size > 0
    assert et_png.is_file() and et_png.stat().st_size > 0
    with pytest.raises(FileExistsError):
        plot_coverage_vs_depth(coverage, cov_png, figsize=(5.8, 5.0))


@pytest.mark.skipif(not TEMPLATE.is_file(), reason="Tilde template not present")
def test_build_deck_synthetic_end_to_end(tmp_path: Path, synthetic_csvs):
    summary_csv, coverage_csv = synthetic_csvs
    out_pptx = tmp_path / "synthetic_deck.pptx"
    fig_dir = tmp_path / "figs"
    path = build_deck(
        template_path=TEMPLATE,
        summary_csv=summary_csv,
        coverage_long_csv=coverage_csv,
        out_pptx=out_pptx,
        fig_dir=fig_dir,
    )
    assert path == out_pptx
    report = verify_deck(out_pptx, expected_slides=4)
    assert report["n_slides"] == 4
    assert report["slides"][0]["layout"] == "Title Slide Light"
    assert report["slides"][1]["layout"] == "Callout box (purple)"
    assert report["slides"][2]["layout"] == "Title Content Image"
    assert report["slides"][3]["layout"] == "Title Content Image"
    assert (fig_dir / "coverage_vs_depth.png").is_file()
    assert (fig_dir / "expected_reads_complete.png").is_file()
    # Template file must remain untouched.
    assert TEMPLATE.is_file()
    with pytest.raises(FileExistsError):
        build_deck(
            template_path=TEMPLATE,
            summary_csv=summary_csv,
            coverage_long_csv=coverage_csv,
            out_pptx=out_pptx,
            fig_dir=tmp_path / "figs2",
        )
