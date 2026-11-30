#!/usr/bin/env python3
"""Classical coupon coverage vs hybrid-device event capacity (outer yield model).

Writes new outputs under results/hybrid_device_coupon/ and
figures/hybrid_device_coupon/. Does not overwrite existing coupon or
squiggle results.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from . import READ_GRID
from .compare import id_aware_coverage
from .coupon_stats import exact_coverage
from .device_yield import (
    COVERAGE_TARGETS,
    PORE_COUNTS,
    capacity_table,
    coverage_targets_table,
    expected_success_events,
    monte_carlo_midpoint_summary,
    scenario_params,
)
from .load_data import load_beck, load_blood
from .plot_theme import TILDE_ACCENTS, TILDE_SECONDARY, find_clipped_text, set_plot_theme


ROOT = Path(__file__).resolve().parents[2]
# New tree when the pore grid changed (includes 100k); prior hybrid_device_coupon/ kept.
OUT_RESULTS = ROOT / "results" / "hybrid_device_coupon_100k_grid"
OUT_FIGS = ROOT / "figures" / "hybrid_device_coupon_100k_grid"
SUMMARY_PATH = ROOT / "results" / "coupon_collector_compare" / "coupon_summary_three_datasets.csv"
ID_COMPARE_PATH = ROOT / "results" / "coupon_squiggle_sim_v104" / "compare_summary.csv"
V104_ROOT = ROOT / "results" / "coupon_squiggle_sim_v104"

# Successful events and coupon "reads" are the same sampling count under the
# outer model (one successful translocation = one abundance-weighted draw).
READ_EVENT_GRID = tuple(sorted(set(READ_GRID) | {int(round(expected_success_events(n, scenario_params()["midpoint"]))) for n in PORE_COUNTS}))


def _probs_from_abundance(abundance: np.ndarray) -> np.ndarray:
    x = np.asarray(abundance, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    if x.size == 0:
        raise ValueError("no positive abundances")
    return x / x.sum()


def load_beck_blood_probs() -> dict[str, np.ndarray]:
    beck = load_beck(ROOT / "data" / "CALC-msb201182-sup-0002.xlsx")
    blood = load_blood(ROOT / "data" / "blood_ms_concentration.xlsx")
    return {
        "beck": _probs_from_abundance(beck["abundance"].to_numpy()),
        "blood": _probs_from_abundance(blood["abundance"].to_numpy()),
    }


def load_ccle_line_probs() -> list[tuple[str, np.ndarray]]:
    path = ROOT / "data" / "summed_sn_non_normalized_v1.1.csv"
    raw = pd.read_csv(path)
    meta = {"Protein.Id", "Gene.Symbol", "Description", "Group.ID"}
    pep_cols = [c for c in raw.columns if c.endswith(".Peptides")]
    sample_cols = [c for c in raw.columns if c not in meta and c not in pep_cols]
    biol_cols = [c for c in sample_cols if not c.lower().startswith("bridge_")]
    out = []
    for col in biol_cols:
        vals = raw[col].to_numpy(dtype=float)
        mask = np.isfinite(vals) & (vals > 0)
        if mask.sum() < 10:
            continue
        probs = vals[mask] / vals[mask].sum()
        out.append((col, probs))
    if not out:
        raise ValueError("no CCLE biological sample columns with positive S/N")
    return out


def coverage_at_n(probs: np.ndarray, n_reads: float) -> dict:
    n = int(max(0, round(n_reads)))
    return exact_coverage(probs, n)


def device_coverage_table(
    probs_map: dict[str, np.ndarray],
    ccle_lines: list[tuple[str, np.ndarray]],
    cap: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for _, crow in cap.iterrows():
        n_exp = float(crow["expected_success_events"])
        scenario = crow["scenario"]
        n_pores = int(crow["n_pores"])
        for dataset, probs in probs_map.items():
            c = coverage_at_n(probs, n_exp)
            rows.append(
                {
                    "dataset": dataset,
                    "scenario": scenario,
                    "n_pores": n_pores,
                    "expected_success_events": n_exp,
                    "coverage_fraction": c["coverage_fraction"],
                    "expected_proteins_seen": c["expected_proteins_seen"],
                    "n_proteins": c["n_proteins"],
                    "layer": "statistical",
                }
            )
        # CCLE: median coverage across lines at this capacity
        covs = []
        n_seen = []
        n_prots = []
        for _, probs in ccle_lines:
            c = coverage_at_n(probs, n_exp)
            covs.append(c["coverage_fraction"])
            n_seen.append(c["expected_proteins_seen"])
            n_prots.append(c["n_proteins"])
        rows.append(
            {
                "dataset": "ccle_median_line",
                "scenario": scenario,
                "n_pores": n_pores,
                "expected_success_events": n_exp,
                "coverage_fraction": float(np.median(covs)),
                "expected_proteins_seen": float(np.median(n_seen)),
                "n_proteins": float(np.median(n_prots)),
                "layer": "statistical",
                "coverage_q25": float(np.quantile(covs, 0.25)),
                "coverage_q75": float(np.quantile(covs, 0.75)),
            }
        )
    return pd.DataFrame(rows)


def gap_report(summary: pd.DataFrame, cap: pd.DataFrame) -> pd.DataFrame:
    """E[T] vs device capacity (orders of magnitude)."""
    mid = cap[cap["scenario"] == "midpoint"].copy()
    rows = []
    for _, srow in summary.iterrows():
        et = float(srow["expected_reads"])
        for _, crow in mid.iterrows():
            n_exp = float(crow["expected_success_events"])
            rows.append(
                {
                    "dataset": srow["dataset"],
                    "n_proteins": srow["n_proteins"],
                    "expected_reads_ET": et,
                    "n_pores": int(crow["n_pores"]),
                    "device_expected_events_midpoint": n_exp,
                    "log10_ET_over_device": float(np.log10(et / n_exp)) if n_exp > 0 else np.nan,
                    "device_fraction_of_ET": n_exp / et if et > 0 else np.nan,
                }
            )
    return pd.DataFrame(rows)


def targets_for_datasets(
    probs_map: dict[str, np.ndarray],
    ccle_lines: list[tuple[str, np.ndarray]],
) -> pd.DataFrame:
    mid = scenario_params()["midpoint"]
    frames = []
    for name, probs in probs_map.items():
        frames.append(coverage_targets_table(probs, name, mid))
    # CCLE: use line closest to median E[T] as representative for target search
    from .coupon_stats import harmonic_coupon_collector

    ets = [(harmonic_coupon_collector(p)["expected_reads"], name, p) for name, p in ccle_lines]
    ets.sort(key=lambda x: x[0])
    med_et = ets[len(ets) // 2]
    frames.append(coverage_targets_table(med_et[2], "ccle_median_line", mid))
    out = pd.concat(frames, ignore_index=True)
    out["representative_ccle_sample"] = np.where(
        out["dataset"] == "ccle_median_line", med_et[1], ""
    )
    return out


def join_id_aware(device_cov: pd.DataFrame) -> pd.DataFrame | None:
    """If v10.4 ID compare exists, attach ID-aware coverage at device N for beck/blood."""
    if not ID_COMPARE_PATH.exists():
        return None
    # Prefer per-protein recall tables for exact ID-aware coverage
    from .compare import id_aware_coverage

    rows = []
    for panel in ("beck", "blood"):
        mapped_path = (
            ROOT / "results" / "coupon_squiggle_sim_v104" / panel / "mapped_with_recall.csv"
        )
        if not mapped_path.exists():
            continue
        mapped = pd.read_csv(mapped_path)
        probs = mapped["probability"].to_numpy(dtype=float)
        recalls = mapped["recall"].to_numpy(dtype=float)
        for _, crow in device_cov[
            (device_cov["dataset"] == panel) & (device_cov["layer"] == "statistical")
        ].iterrows():
            n = int(max(0, round(float(crow["expected_success_events"]))))
            idc = id_aware_coverage(probs, recalls, n)
            rows.append(
                {
                    "dataset": panel,
                    "scenario": crow["scenario"],
                    "n_pores": int(crow["n_pores"]),
                    "expected_success_events": float(crow["expected_success_events"]),
                    "coverage_fraction": idc["coverage_fraction"],
                    "expected_proteins_seen": idc["expected_proteins_seen"],
                    "n_proteins": idc["n_proteins"],
                    "layer": "id_aware",
                }
            )
    if not rows:
        return None
    return pd.DataFrame(rows)


def _save_fig(fig: plt.Figure, path: Path) -> None:
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing figure: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    clipped = find_clipped_text(fig)
    if clipped:
        plt.close(fig)
        raise RuntimeError(f"clipped text in figure {path}: {clipped}")
    fig.savefig(path, dpi=600)
    plt.close(fig)


def plot_capacity_by_pores(cap: pd.DataFrame, path: Path) -> None:
    set_plot_theme()
    d = cap.copy()
    d["n_pores_label"] = d["n_pores"].map(lambda n: f"{n:,}")
    order = [f"{n:,}" for n in PORE_COUNTS]
    fig, ax = plt.subplots(figsize=(11, 8))
    sns.barplot(
        data=d,
        x="n_pores_label",
        y="expected_success_events",
        hue="scenario",
        order=order,
        hue_order=["optimistic", "midpoint", "pessimistic"],
        palette=TILDE_ACCENTS[:3],
        ax=ax,
    )
    ax.set_yscale("log")
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("Expected successful events")
    ax.set_title("Hybrid device event capacity by pore count")
    ax.tick_params(axis="x", labelrotation=0)
    _save_fig(fig, path)


def plot_coverage_vs_pores(device_cov: pd.DataFrame, path: Path) -> None:
    set_plot_theme()
    d = device_cov[device_cov["layer"] == "statistical"].copy()
    d["n_pores_label"] = d["n_pores"].map(lambda n: f"{n:,}")
    fig, ax = plt.subplots(figsize=(11, 8))
    for i, dataset in enumerate(["beck", "blood", "ccle_median_line"]):
        sub = d[(d["dataset"] == dataset) & (d["scenario"] == "midpoint")].sort_values(
            "n_pores"
        )
        ax.plot(
            sub["n_pores"],
            sub["coverage_fraction"],
            marker="o",
            color=TILDE_ACCENTS[i],
            label=dataset,
        )
    ax.set_xscale("log")
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("Expected proteome coverage fraction")
    ax.set_title("Midpoint-device coverage vs pore count")
    ax.set_ylim(0, 1.05)
    ax.legend(title="dataset")
    _save_fig(fig, path)


def plot_coverage_vs_pores_with_bands(device_cov: pd.DataFrame, path: Path) -> None:
    """Midpoint coverage vs pores, with optimistic–pessimistic outer-model bands."""
    set_plot_theme()
    d = device_cov[device_cov["layer"] == "statistical"].copy()
    datasets = ["beck", "blood", "ccle_median_line"]
    fig, ax = plt.subplots(figsize=(11, 8))
    for i, dataset in enumerate(datasets):
        sub = d[d["dataset"] == dataset]
        mid = sub[sub["scenario"] == "midpoint"].sort_values("n_pores")
        opt = sub[sub["scenario"] == "optimistic"].sort_values("n_pores")
        pes = sub[sub["scenario"] == "pessimistic"].sort_values("n_pores")
        if mid.empty or opt.empty or pes.empty:
            raise ValueError(f"missing scenario rows for dataset {dataset}")
        # Align on pore count
        pores = mid["n_pores"].to_numpy()
        if not (
            np.array_equal(pores, opt["n_pores"].to_numpy())
            and np.array_equal(pores, pes["n_pores"].to_numpy())
        ):
            raise ValueError(f"pore-count mismatch across scenarios for {dataset}")
        lo = np.minimum(pes["coverage_fraction"].to_numpy(), opt["coverage_fraction"].to_numpy())
        hi = np.maximum(pes["coverage_fraction"].to_numpy(), opt["coverage_fraction"].to_numpy())
        color = TILDE_ACCENTS[i]
        ax.fill_between(pores, lo, hi, color=color, alpha=0.22, linewidth=0)
        ax.plot(
            pores,
            mid["coverage_fraction"].to_numpy(),
            marker="o",
            color=color,
            label=dataset,
        )
    ax.set_xscale("log")
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("Expected proteome coverage fraction")
    ax.set_title(
        "Device coverage vs pores (midpoint line; band = optimistic–pessimistic)"
    )
    ax.set_ylim(0, 1.05)
    ax.legend(title="dataset")
    _save_fig(fig, path)


def plot_gap_et_vs_device(gap: pd.DataFrame, path: Path) -> None:
    set_plot_theme()
    d = gap.copy()
    fig, ax = plt.subplots(figsize=(11, 8))
    sns.barplot(
        data=d,
        x="n_pores",
        y="log10_ET_over_device",
        hue="dataset",
        palette=TILDE_ACCENTS[:3],
        ax=ax,
    )
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("log10(E[T] / device events)")
    ax.set_title("Orders of magnitude: coupon E[T] above midpoint device capacity")
    ax.tick_params(axis="x", labelrotation=90)
    _save_fig(fig, path)


def build_reads_coverage_long(panels: Sequence[str] = ("beck", "blood")) -> pd.DataFrame:
    """Statistical and ID-aware coverage vs n_reads (= successful events)."""
    rows = []
    for panel in panels:
        mapped_path = V104_ROOT / panel / "mapped_with_recall.csv"
        if not mapped_path.exists():
            raise FileNotFoundError(f"missing v10.4 mapped panel: {mapped_path}")
        mapped = pd.read_csv(mapped_path)
        probs = mapped["probability"].to_numpy(dtype=float)
        recalls = mapped["recall"].to_numpy(dtype=float)
        for n in READ_EVENT_GRID:
            stat = exact_coverage(probs, int(n))
            rows.append(
                {
                    "dataset": panel,
                    "n_reads": int(n),
                    "coverage_fraction": stat["coverage_fraction"],
                    "expected_proteins_seen": stat["expected_proteins_seen"],
                    "layer": "statistical",
                }
            )
            idc = id_aware_coverage(probs, recalls, int(n))
            rows.append(
                {
                    "dataset": panel,
                    "n_reads": int(n),
                    "coverage_fraction": idc["coverage_fraction"],
                    "expected_proteins_seen": idc["expected_proteins_seen"],
                    "layer": "id_aware",
                }
            )
    return pd.DataFrame(rows)


def plot_coverage_vs_reads_stat_vs_id(
    coverage_long: pd.DataFrame,
    capacity_mid: pd.DataFrame,
    path: Path,
) -> None:
    """Coverage vs successful events/reads: statistical vs nanosim ID-aware.

    Vertical lines mark midpoint hybrid-device capacities at each pore count.
    """
    set_plot_theme()
    fig, axes = plt.subplots(1, 2, figsize=(11, 8), sharey=True)
    layer_style = {"statistical": "-", "id_aware": "--"}
    layer_color = {"statistical": TILDE_ACCENTS[0], "id_aware": TILDE_ACCENTS[1]}
    for ax, dataset in zip(axes, ("beck", "blood")):
        sub = coverage_long[coverage_long["dataset"] == dataset].sort_values("n_reads")
        for layer in ("statistical", "id_aware"):
            s = sub[sub["layer"] == layer]
            ax.plot(
                s["n_reads"],
                s["coverage_fraction"],
                linestyle=layer_style[layer],
                color=layer_color[layer],
                marker="o",
                markersize=4,
                label=layer,
            )
        for _, crow in capacity_mid.sort_values("n_pores").iterrows():
            ax.axvline(
                float(crow["expected_success_events"]),
                color=TILDE_SECONDARY,
                linewidth=0.8,
                alpha=0.7,
            )
        ax.set_xscale("log")
        ax.set_xlabel("Successful events (= reads)")
        ax.set_ylabel("Expected coverage fraction" if ax is axes[0] else "")
        ax.set_title(dataset)
        ax.set_ylim(0, 1.05)
        if ax is axes[0]:
            ax.legend(title="layer", loc="lower right")
        else:
            leg = ax.get_legend()
            if leg is not None:
                leg.remove()
    fig.suptitle(
        "Statistical vs nanosim ID-aware coverage (grey lines: midpoint device capacity)",
        fontsize=12,
    )
    _save_fig(fig, path)


def plot_stat_vs_id(device_cov: pd.DataFrame, path: Path) -> None:
    set_plot_theme()
    d = device_cov[
        (device_cov["scenario"] == "midpoint")
        & (device_cov["dataset"].isin(["beck", "blood"]))
    ].copy()
    if d["layer"].nunique() < 2:
        return
    d["n_pores_label"] = d["n_pores"].map(lambda n: f"{n:,}")
    fig, axes = plt.subplots(1, 2, figsize=(11, 8), sharey=True)
    order = [f"{n:,}" for n in PORE_COUNTS]
    for ax, dataset in zip(axes, ("beck", "blood")):
        sub = d[d["dataset"] == dataset]
        sns.barplot(
            data=sub,
            x="n_pores_label",
            y="coverage_fraction",
            hue="layer",
            order=order,
            hue_order=["statistical", "id_aware"],
            palette=TILDE_ACCENTS[:2],
            ax=ax,
        )
        ax.set_xlabel("Pores per device")
        ax.set_ylabel("Expected coverage fraction" if ax is axes[0] else "")
        ax.set_title(dataset)
        ax.set_ylim(0, 1.05)
        ax.tick_params(axis="x", labelrotation=90)
        if ax is not axes[0]:
            leg = ax.get_legend()
            if leg is not None:
                leg.remove()
    fig.suptitle("Statistical vs ID-aware coverage at midpoint device capacity", fontsize=12)
    _save_fig(fig, path)


def _write_df(df: pd.DataFrame, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing results: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


def write_reads_stat_vs_id() -> dict:
    """Coverage vs successful events/reads: statistical vs nanosim ID-aware."""
    OUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)
    cap_path = OUT_RESULTS / "device_capacity.csv"
    if not cap_path.exists():
        raise FileNotFoundError(f"missing {cap_path}; run the hybrid analysis first")
    cap = pd.read_csv(cap_path)
    capacity_mid = cap[cap["scenario"] == "midpoint"][
        ["n_pores", "expected_success_events"]
    ].copy()
    coverage_long = build_reads_coverage_long()
    out_csv = OUT_RESULTS / "coverage_vs_reads_stat_vs_id.csv"
    _write_df(coverage_long, out_csv)
    fig_path = OUT_FIGS / "coverage_vs_reads_stat_vs_id.png"
    plot_coverage_vs_reads_stat_vs_id(coverage_long, capacity_mid, fig_path)
    return {"coverage_long": coverage_long, "figure": fig_path, "table": out_csv}


def join_id_outputs() -> dict:
    """Attach v10.4 ID-aware coverage to an existing Part A capacity table.

    Writes new files only (does not overwrite Part A CSVs/figures).
    """
    cov_path = OUT_RESULTS / "coverage_at_device_capacity.csv"
    if not cov_path.exists():
        raise FileNotFoundError(
            f"missing {cov_path}; run the full hybrid device analysis first"
        )
    device_cov = pd.read_csv(cov_path)
    # Drop any prior id_aware rows if re-joining from a combined file
    device_cov = device_cov[device_cov["layer"] == "statistical"].copy()
    id_cov = join_id_aware(device_cov)
    if id_cov is None:
        raise FileNotFoundError(
            f"v10.4 ID results not found under {ID_COMPARE_PATH.parent}"
        )
    combined = pd.concat([device_cov, id_cov], ignore_index=True)
    out_cov = OUT_RESULTS / "coverage_at_device_capacity_with_id.csv"
    _write_df(combined, out_cov)
    fig_path = OUT_FIGS / "stat_vs_id_coverage_midpoint_by_dataset.png"
    if not fig_path.exists():
        plot_stat_vs_id(combined, fig_path)
    meta = {
        "id_aware_joined": True,
        "id_source": str(ID_COMPARE_PATH.parent),
        "coverage_with_id": str(out_cov),
        "figure": str(fig_path),
    }
    meta_path = OUT_RESULTS / "run_meta_id_join.json"
    if meta_path.exists():
        raise FileExistsError(f"refusing to overwrite {meta_path}")
    meta_path.write_text(json.dumps(meta, indent=2))
    return {"device_coverage": combined, "id_aware_joined": True}


def run() -> dict:
    OUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    if not SUMMARY_PATH.exists():
        raise FileNotFoundError(
            f"missing classical coupon summary at {SUMMARY_PATH}; "
            "run run_coupon_comparison.py first"
        )
    summary = pd.read_csv(SUMMARY_PATH)

    cap = capacity_table()
    mc = monte_carlo_midpoint_summary(seed=20251111)
    probs_map = load_beck_blood_probs()
    ccle_lines = load_ccle_line_probs()
    device_cov = device_coverage_table(probs_map, ccle_lines, cap)
    gap = gap_report(summary, cap)
    targets = targets_for_datasets(probs_map, ccle_lines)

    id_cov = join_id_aware(device_cov)
    if id_cov is not None:
        device_cov = pd.concat([device_cov, id_cov], ignore_index=True)

    _write_df(cap, OUT_RESULTS / "device_capacity.csv")
    _write_df(mc, OUT_RESULTS / "device_capacity_mc_midpoint.csv")
    _write_df(device_cov, OUT_RESULTS / "coverage_at_device_capacity.csv")
    _write_df(gap, OUT_RESULTS / "gap_ET_vs_device.csv")
    _write_df(targets, OUT_RESULTS / "coverage_targets_pores_needed.csv")

    meta = {
        "model": "N_success = I_ok * n_pores * (1-d) * (1-c) * E",
        "pore_counts": list(PORE_COUNTS),
        "scenarios": {
            k: {
                "clog_rate": v.clog_rate,
                "events_per_pore": v.events_per_pore,
                "fail_exp_rate": v.fail_exp_rate,
                "dead_pore_frac": v.dead_pore_frac,
                "expected_events_at_1e6_pores": expected_success_events(1_000_000, v),
            }
            for k, v in scenario_params().items()
        },
        "coverage_targets": list(COVERAGE_TARGETS),
        "id_aware_joined": id_cov is not None,
        "summary_source": str(SUMMARY_PATH),
    }
    meta_path = OUT_RESULTS / "run_meta.json"
    if meta_path.exists():
        raise FileExistsError(f"refusing to overwrite {meta_path}")
    meta_path.write_text(json.dumps(meta, indent=2))

    plot_capacity_by_pores(cap, OUT_FIGS / "device_capacity_by_pores.png")
    plot_coverage_vs_pores(device_cov, OUT_FIGS / "coverage_vs_pores_midpoint.png")
    plot_coverage_vs_pores_with_bands(
        device_cov, OUT_FIGS / "coverage_vs_pores_outer_model_bands.png"
    )
    plot_gap_et_vs_device(gap, OUT_FIGS / "gap_log10_ET_over_device.png")
    if id_cov is not None:
        plot_stat_vs_id(
            device_cov, OUT_FIGS / "stat_vs_id_coverage_midpoint_by_dataset.png"
        )
        _write_df(device_cov, OUT_RESULTS / "coverage_at_device_capacity_with_id.csv")

    return {
        "capacity": cap,
        "device_coverage": device_cov,
        "gap": gap,
        "targets": targets,
        "id_aware_joined": id_cov is not None,
    }


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--join-id",
        action="store_true",
        help="Only join existing v10.4 ID results onto Part A capacity tables",
    )
    ap.add_argument(
        "--plot-reads",
        action="store_true",
        help="Plot statistical vs ID-aware coverage vs successful events/reads",
    )
    args = ap.parse_args(argv)
    if args.join_id:
        res = join_id_outputs()
        print("Joined ID-aware coverage into", OUT_RESULTS)
        print("ID-aware joined:", res["id_aware_joined"])
        return 0
    if args.plot_reads:
        res = write_reads_stat_vs_id()
        print("Wrote", res["table"])
        print("Wrote", res["figure"])
        return 0
    res = run()
    print("Wrote hybrid device coupon outputs to", OUT_RESULTS)
    print("Figures:", OUT_FIGS)
    print("ID-aware joined:", res["id_aware_joined"])
    mid_1m = res["capacity"]
    mid_1m = mid_1m[
        (mid_1m["scenario"] == "midpoint") & (mid_1m["n_pores"] == 1_000_000)
    ]["expected_success_events"].iloc[0]
    print(f"Midpoint capacity at 1M pores: {mid_1m:.3e} events")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
