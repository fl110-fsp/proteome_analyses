"""Tests for the hybrid-device coupon slide deck builder.

Fixtures are obviously synthetic (toy coverages and ranks), not real
Beck / plasma / CCLE values.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from code.slides.build_hybrid_device_deck import (
    build_deck,
    plot_coverage_bands,
    plot_pores_map_to_reads,
)
from code.slides.build_coupon_coverage_deck import verify_deck

TEMPLATE = Path.home() / "ppt_template" / "ppt_template.pptx"
PORES = [100, 1_000, 10_000, 100_000, 1_000_000]


def _write_synthetic_results(root: Path) -> dict[str, Path]:
    hybrid = root / "hybrid"
    v104 = root / "v104"
    ranks = root / "ranks"
    classical = root / "classical"
    for p in (hybrid, v104, ranks, classical):
        p.mkdir(parents=True)

    cap_rows = []
    for scenario, scale in (("optimistic", 2.0), ("midpoint", 1.0), ("pessimistic", 0.4)):
        for n in PORES:
            cap_rows.append(
                {
                    "scenario": scenario,
                    "n_pores": n,
                    "expected_success_events": scale * n * 40.0,
                    "param_clog_rate": 0.05,
                    "param_events_per_pore": 60.0,
                    "param_fail_exp_rate": 0.03,
                    "param_dead_pore_frac": 0.175,
                }
            )
    capacity = pd.DataFrame(cap_rows)
    capacity.to_csv(hybrid / "device_capacity.csv", index=False)

    cov_rows = []
    for dataset, base in (("beck", 0.2), ("blood", 0.1), ("ccle_median_line", 0.3)):
        for scenario, bump in (("optimistic", 0.05), ("midpoint", 0.0), ("pessimistic", -0.05)):
            for i, n in enumerate(PORES):
                cov = min(0.99, max(0.01, base + 0.15 * i + bump))
                n_ev = float(
                    capacity[
                        (capacity.scenario == scenario) & (capacity.n_pores == n)
                    ]["expected_success_events"].iloc[0]
                )
                cov_rows.append(
                    {
                        "dataset": dataset,
                        "scenario": scenario,
                        "n_pores": n,
                        "expected_success_events": n_ev,
                        "coverage_fraction": cov,
                        "expected_proteins_seen": cov * 100,
                        "n_proteins": 100,
                        "layer": "statistical",
                    }
                )
                if scenario == "midpoint" and dataset in ("beck", "blood"):
                    cov_rows.append(
                        {
                            "dataset": dataset,
                            "scenario": scenario,
                            "n_pores": n,
                            "expected_success_events": n_ev,
                            "coverage_fraction": cov * 0.02,
                            "expected_proteins_seen": cov * 2,
                            "n_proteins": 100,
                            "layer": "id_aware",
                        }
                    )
    cov = pd.DataFrame(cov_rows)
    cov.to_csv(hybrid / "coverage_at_device_capacity.csv", index=False)
    cov.to_csv(hybrid / "coverage_at_device_capacity_with_id.csv", index=False)

    tgt = []
    for dataset in ("beck", "blood", "ccle_median_line"):
        for t, pores in ((0.5, 1e3), (0.9, 1e4), (0.99, 1e5)):
            tgt.append(
                {
                    "dataset": dataset,
                    "coverage_target": t,
                    "n_reads_needed": pores * 40,
                    "pores_needed_midpoint": pores,
                    "within_1M_pores": pores <= 1e6,
                    "reachable_by_1e12_reads": True,
                }
            )
    pd.DataFrame(tgt).to_csv(hybrid / "coverage_targets_pores_needed.csv", index=False)

    gap = []
    for dataset in ("beck", "blood", "ccle_median_line"):
        for n in PORES:
            gap.append(
                {
                    "dataset": dataset,
                    "n_proteins": 100,
                    "expected_reads_ET": 1e9,
                    "n_pores": n,
                    "device_expected_events_midpoint": n * 40,
                    "log10_ET_over_device": 5.0 - np.log10(n),
                    "device_fraction_of_ET": (n * 40) / 1e9,
                }
            )
    pd.DataFrame(gap).to_csv(hybrid / "gap_ET_vs_device.csv", index=False)

    per = []
    for i in range(12):
        per.append(
            {
                "cell_line": f"L{i}",
                "lineage": "BREAST" if i < 6 else "LUNG",
                "sample": f"L{i}_X",
                "n_proteins": 100,
                "expected_reads_ET": 1e9,
                "abundance_ratio": 10.0,
                "cov_mid_100": 0.2,
                "cov_mid_1000": 0.5,
                "cov_mid_10000": 0.92 + 0.005 * i,
                "cov_mid_100000": 0.99,
                "cov_mid_1000000": 1.0,
            }
        )
    pd.DataFrame(per).to_csv(hybrid / "ccle_per_line_coverage_midpoint.csv", index=False)

    lin = []
    for lineage in ("BREAST", "LUNG"):
        for n in PORES:
            lin.append(
                {
                    "n_pores": n,
                    "n_events_midpoint": n * 40,
                    "lineage": lineage,
                    "n_lines": 6,
                    "median": 0.95,
                    "q25": 0.94,
                    "q75": 0.96,
                    "min": 0.93,
                    "max": 0.97,
                }
            )
    pd.DataFrame(lin).to_csv(hybrid / "ccle_lineage_coverage_midpoint.csv", index=False)

    reads = []
    for dataset in ("beck", "blood"):
        for layer, scale in (("statistical", 1.0), ("id_aware", 0.02)):
            for i, n in enumerate([1e3, 1e4, 1e5, 1e6, 1e7, 1e9]):
                reads.append(
                    {
                        "dataset": dataset,
                        "n_reads": int(n),
                        "coverage_fraction": min(0.99, (0.1 + 0.15 * i) * scale),
                        "expected_proteins_seen": 10,
                        "layer": layer,
                    }
                )
    pd.DataFrame(reads).to_csv(hybrid / "coverage_vs_reads_stat_vs_id.csv", index=False)

    pd.DataFrame(
        [
            {"dataset": "beck", "n_proteins": 11, "expected_reads": 1.11e9},
            {"dataset": "blood", "n_proteins": 22, "expected_reads": 2.22e11},
            {"dataset": "ccle_median_line", "n_proteins": 33, "expected_reads": 3.33e8},
        ]
    ).to_csv(classical / "coupon_summary_three_datasets.csv", index=False)

    pd.DataFrame(
        [
            {"panel": "beck", "sim_version": "v10.4", "n_mapped": 11, "coupon_expected_reads": 1e9, "id_accuracy": 0.002},
            {"panel": "blood", "sim_version": "v10.4", "n_mapped": 22, "coupon_expected_reads": 1e11, "id_accuracy": 0.003},
        ]
    ).to_csv(v104 / "compare_summary.csv", index=False)

    for fname, n in (
        ("beck_protein_rank.csv", 20),
        ("blood_protein_rank.csv", 15),
        ("ccle_median_protein_rank.csv", 25),
    ):
        abund = np.linspace(100, 1, n)
        pd.DataFrame(
            {
                "rank": np.arange(1, n + 1),
                "protein_id": [f"P{i}" for i in range(n)],
                "abundance": abund,
                "probability": abund / abund.sum(),
                "gene_symbol": [f"G{i}" for i in range(n)],
                "n_lines_detected": np.full(n, 3),
                "frac_lines_detected": np.full(n, 0.5),
            }
        ).to_csv(ranks / fname, index=False)

    pd.DataFrame(
        [{"dataset": "beck", "n_pores": 10000, "n_events_midpoint": 4e5, "coverage_fraction": 0.6,
          "n_proteins_pseen_ge_0.5": 10, "frac_proteins_pseen_ge_0.5": 0.5, "max_rank_pseen_ge_0.5": 10}]
    ).to_csv(ranks / "abundance_rank_detection_by_pores_summary.csv", index=False)

    from code.slides.build_hybrid_device_deck import default_result_paths

    return default_result_paths(hybrid=hybrid, v104=v104, ranks=ranks, classical=classical)


def test_plot_helpers_synthetic(tmp_path: Path):
    paths = _write_synthetic_results(tmp_path / "data")
    capacity = pd.read_csv(paths["capacity"])
    cov = pd.read_csv(paths["device_cov"])
    out1 = tmp_path / "bands.png"
    out2 = tmp_path / "map.png"
    plot_coverage_bands(cov, out1, (5.8, 5.0))
    plot_pores_map_to_reads(capacity, cov, out2, (5.8, 5.0))
    assert out1.is_file() and out2.is_file()


@pytest.mark.skipif(not TEMPLATE.is_file(), reason="Tilde template not present")
def test_build_deck_synthetic_end_to_end(tmp_path: Path):
    paths = _write_synthetic_results(tmp_path / "data")
    out_pptx = tmp_path / "hybrid_deck.pptx"
    fig_dir = tmp_path / "figs"
    path = build_deck(
        template_path=TEMPLATE,
        out_pptx=out_pptx,
        fig_dir=fig_dir,
        result_paths=paths,
    )
    assert path == out_pptx
    report = verify_deck(out_pptx, expected_slides=11)
    assert report["n_slides"] == 11
    assert report["slides"][0]["layout"] == "Title Slide Light"
    assert report["slides"][1]["layout"] == "Callout box (purple)"
    assert report["slides"][7]["layout"] == "Large Statement A"
    assert TEMPLATE.is_file()
