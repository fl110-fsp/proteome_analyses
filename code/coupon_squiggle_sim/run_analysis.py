#!/usr/bin/env python3
"""Run coupon-collector vs nanosim ID comparison for Beck and blood panels."""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import pandas as pd

from . import READ_GRID, SEED
from .compare import build_comparison
from .identify import evaluate_identification, load_event_features
from .load_data import load_beck, load_blood
from .map_sequences import map_beck, map_blood, write_panel_fasta
from .plotting import (
    plot_abundance_rank,
    plot_compare_coverage,
    plot_confusion,
    plot_coverage_at_depths,
    plot_depth_dwell,
    plot_recall_vs_abundance,
)
from .simulate_events import run_nanosim


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SIM_VERSION = "v10.4"
# v10.4 outputs go to a new tree so prior v10.3 results are not overwritten.
RESULTS_ROOT_BY_VERSION = {
    "v10.3": ROOT / "results" / "coupon_squiggle_sim",
    "v10.4": ROOT / "results" / "coupon_squiggle_sim_v104",
}
FIGURES_ROOT_BY_VERSION = {
    "v10.3": ROOT / "figures" / "coupon_squiggle_sim",
    "v10.4": ROOT / "figures" / "coupon_squiggle_sim_v104",
}


def _panel_paths(panel: str, sim_version: str = DEFAULT_SIM_VERSION) -> dict:
    results_root = RESULTS_ROOT_BY_VERSION.get(
        sim_version, ROOT / "results" / f"coupon_squiggle_sim_{sim_version.replace('.', '')}"
    )
    figures_root = FIGURES_ROOT_BY_VERSION.get(
        sim_version, ROOT / "figures" / f"coupon_squiggle_sim_{sim_version.replace('.', '')}"
    )
    return {
        "results": results_root / panel,
        "figures": figures_root / panel,
        "results_root": results_root,
        "figures_root": figures_root,
    }


def run_panel(
    panel: str,
    *,
    n_runs: int,
    n_per_run: int,
    workers: int,
    skip_sim: bool,
    overwrite: bool,
    sim_version: str = DEFAULT_SIM_VERSION,
) -> dict:
    paths = _panel_paths(panel, sim_version)
    paths["results"].mkdir(parents=True, exist_ok=True)
    paths["figures"].mkdir(parents=True, exist_ok=True)

    fasta_path = ROOT / "human_proteome.fasta"
    if panel == "beck":
        raw = load_beck(ROOT / "data" / "CALC-msb201182-sup-0002.xlsx")
        mapped, report = map_beck(raw, fasta_path)
    elif panel == "blood":
        raw = load_blood(ROOT / "data" / "blood_ms_concentration.xlsx")
        mapped, report = map_blood(raw, fasta_path)
    else:
        raise ValueError(panel)

    print(
        f"[{panel}] input={report['n_input']} mapped={report['n_mapped']} "
        f"unmapped={report['n_unmapped']}",
        flush=True,
    )
    (paths["results"] / "mapping_report.json").write_text(json.dumps(report, indent=2))
    mapped.drop(columns=["sequence"]).to_csv(paths["results"] / "mapped_panel.csv", index=False)

    panel_fa = paths["results"] / "panel.fasta"
    write_panel_fasta(mapped, panel_fa)

    events_dir = paths["results"] / "events"
    if skip_sim and events_dir.exists() and any(events_dir.glob("shard_*.parquet")):
        print(f"[{panel}] skip_sim: using existing events in {events_dir}", flush=True)
    else:
        t0 = time.time()
        run_nanosim(
            panel_fa,
            events_dir,
            sim_version=sim_version,
            n_runs=n_runs,
            n_per_run=n_per_run,
            workers=workers,
            seed=SEED,
            overwrite=overwrite,
        )
        print(f"[{panel}] nanosim wall time {time.time() - t0:.1f}s", flush=True)

    print(f"[{panel}] loading event features...", flush=True)
    events = load_event_features(events_dir)
    print(f"[{panel}] events loaded: {len(events)}", flush=True)

    print(f"[{panel}] identifying...", flush=True)
    t1 = time.time()
    id_res = evaluate_identification(events)
    print(
        f"[{panel}] ID accuracy={id_res['overall_accuracy']:.4f} "
        f"classes={id_res['n_classes']} ({time.time() - t1:.1f}s)",
        flush=True,
    )
    id_res["per_protein_recall"].to_csv(paths["results"] / "per_protein_recall.csv", index=False)
    id_res["test_predictions"].to_csv(paths["results"] / "test_predictions.csv", index=False)
    id_res["confusion_top40"].to_csv(paths["results"] / "confusion_top40.csv")
    (paths["results"] / "id_summary.json").write_text(
        json.dumps(
            {
                "overall_accuracy": id_res["overall_accuracy"],
                "n_train": id_res["n_train"],
                "n_test": id_res["n_test"],
                "n_classes": id_res["n_classes"],
            },
            indent=2,
        )
    )

    cmp = build_comparison(
        mapped,
        id_res["per_protein_recall"],
        READ_GRID,
        mean_recall_fallback=float(id_res["overall_accuracy"]),
    )
    coverage = cmp["coverage"]
    coverage.to_csv(paths["results"] / "coverage_grid.csv", index=False)
    mapped_with_recall = cmp["mapped_with_recall"]
    mapped_with_recall.to_csv(paths["results"] / "mapped_with_recall.csv", index=False)
    (paths["results"] / "coupon_summary.json").write_text(json.dumps(cmp["coupon"], indent=2))
    print(
        f"[{panel}] harmonic coupon E[T]={cmp['coupon']['expected_reads']:.3e} "
        f"n={cmp['coupon']['n_proteins']}",
        flush=True,
    )

    ev_sum = (
        events.groupby("protein_name", as_index=False)
        .agg(amp_norm=("amp_norm", "mean"), dwell_ms=("dwell_ms", "median"))
        .rename(columns={"protein_name": "protein_id"})
        .merge(
            mapped_with_recall[["protein_id", "probability"]],
            on="protein_id",
            how="inner",
        )
    )

    plot_abundance_rank(
        mapped_with_recall,
        paths["figures"] / "abundance_rank.png",
        title=f"{panel}: abundance rank",
    )
    plot_coverage_at_depths(
        coverage,
        paths["figures"] / "coverage_at_depths.png",
        title=f"{panel}: proteome coverage at fixed read depths",
    )
    plot_recall_vs_abundance(
        mapped_with_recall,
        paths["figures"] / "recall_vs_abundance.png",
        title=f"{panel}: ID recall vs abundance rank",
    )
    plot_confusion(
        id_res["confusion_top40"],
        paths["figures"] / "confusion_top40.png",
        title=f"{panel}: confusion (top 40 abundant in test)",
    )
    plot_depth_dwell(
        ev_sum,
        paths["figures"] / "depth_dwell.png",
        title=f"{panel}: simulated depth and dwell",
    )

    summary = {
        "panel": panel,
        "sim_version": sim_version,
        "n_mapped": int(len(mapped)),
        "coupon_expected_reads": cmp["coupon"]["expected_reads"],
        "id_accuracy": id_res["overall_accuracy"],
        "coverage": coverage.to_dict(orient="records"),
    }
    (paths["results"] / "summary.json").write_text(json.dumps(summary, indent=2))
    return {"coverage": coverage, "summary": summary}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panels", nargs="+", default=["beck", "blood"], choices=["beck", "blood"])
    ap.add_argument("--sim-version", default=DEFAULT_SIM_VERSION)
    ap.add_argument("--n-runs", type=int, default=2)
    ap.add_argument("--n-per-run", type=int, default=10)
    ap.add_argument("--workers", type=int, default=max(1, min(8, os.cpu_count() or 1)))
    ap.add_argument("--skip-sim", action="store_true")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args(argv)

    results = {}
    for panel in args.panels:
        results[panel] = run_panel(
            panel,
            n_runs=args.n_runs,
            n_per_run=args.n_per_run,
            workers=args.workers,
            skip_sim=args.skip_sim,
            overwrite=args.overwrite,
            sim_version=args.sim_version,
        )

    if "beck" in results and "blood" in results:
        paths0 = _panel_paths("beck", args.sim_version)
        compare_dir = paths0["figures_root"] / "compare"
        compare_dir.mkdir(parents=True, exist_ok=True)
        compare_fig = compare_dir / "beck_vs_blood_coverage.png"
        if compare_fig.exists() and not args.overwrite:
            print(f"Compare figure exists, leaving in place: {compare_fig}", flush=True)
        else:
            plot_compare_coverage(
                results["beck"]["coverage"],
                results["blood"]["coverage"],
                compare_fig,
            )
        summary_rows = []
        for panel, res in results.items():
            row = {
                "panel": panel,
                "sim_version": res["summary"].get("sim_version", args.sim_version),
                "n_mapped": res["summary"]["n_mapped"],
                "coupon_expected_reads": res["summary"]["coupon_expected_reads"],
                "id_accuracy": res["summary"]["id_accuracy"],
            }
            for rec in res["coverage"].to_dict(orient="records"):
                row[f"cov_{rec['layer']}_{rec['n_reads']}"] = rec["coverage_fraction"]
            summary_rows.append(row)
        out_csv = paths0["results_root"] / "compare_summary.csv"
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        if out_csv.exists() and not args.overwrite:
            print(f"Compare summary exists, leaving in place: {out_csv}", flush=True)
        else:
            pd.DataFrame(summary_rows).to_csv(out_csv, index=False)
            print(f"Wrote {out_csv}", flush=True)

    print("Done.", flush=True)
    for panel, res in results.items():
        s = res["summary"]
        print(
            f"{panel}: mapped={s['n_mapped']} coupon_E[T]={s['coupon_expected_reads']:.3e} "
            f"id_acc={s['id_accuracy']:.4f}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
