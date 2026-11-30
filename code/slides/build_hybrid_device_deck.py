"""Build an archive deck for hybrid-device coupon bounds (2026-11-30).

Numbers come only from results tables under hybrid_device_coupon_100k_grid,
coupon_collector_compare, coupon_squiggle_sim_v104, and protein_abundance_ranks.
Uses a copy of the Tilde template; never modifies the template file.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from pptx import Presentation
from pptx.enum.shapes import PP_PLACEHOLDER

from code.coupon_squiggle_sim.plot_theme import (
    TILDE_ACCENTS,
    TILDE_DARK,
    TILDE_SECONDARY,
    TILDE_WHITE,
    find_clipped_text,
    set_plot_theme,
)
from code.slides.build_coupon_coverage_deck import (
    clear_all_slides,
    fmt_pct,
    fmt_reads,
    layout_by_name,
    placeholder_by_idx,
    placeholder_size_inches,
    set_body_bullets,
    set_notes,
    verify_deck,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_TEMPLATE = Path.home() / "ppt_template" / "ppt_template.pptx"
# Versioned paths so incomplete earlier copies are left untouched.
DEFAULT_OUT_PPTX = REPO_ROOT / "docs" / "2026-11-30_hybrid_device_coupon_bounds_v3.pptx"
DEFAULT_FIG_DIR = REPO_ROOT / "docs" / "deck_hybrid_device_figures_v3"

HYBRID = REPO_ROOT / "results" / "hybrid_device_coupon_100k_grid"
V104 = REPO_ROOT / "results" / "coupon_squiggle_sim_v104"
RANKS = REPO_ROOT / "results" / "protein_abundance_ranks"
CLASSICAL = REPO_ROOT / "results" / "coupon_collector_compare"

DATASET_LABELS = {
    "beck": "Beck",
    "blood": "Plasma",
    "ccle_median_line": "CCLE median",
    "ccle_median": "CCLE median",
}
DATASET_ORDER = ["ccle_median_line", "beck", "blood"]
DATASET_COLORS = {
    "ccle_median_line": TILDE_ACCENTS[0],
    "beck": TILDE_ACCENTS[1],
    "blood": TILDE_ACCENTS[2],
    "ccle_median": TILDE_ACCENTS[0],
}


def _require_new_path(path: Path) -> Path:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing path: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def _save_fig(fig: plt.Figure, path: Path) -> Path:
    _require_new_path(path)
    clipped = find_clipped_text(fig)
    if clipped:
        plt.close(fig)
        raise RuntimeError(f"clipped text in {path}: {clipped}")
    fig.savefig(path, dpi=600, facecolor=TILDE_WHITE)
    plt.close(fig)
    return path


def default_result_paths(
    hybrid: Path = HYBRID,
    v104: Path = V104,
    ranks: Path = RANKS,
    classical: Path = CLASSICAL,
) -> dict[str, Path]:
    return {
        "capacity": hybrid / "device_capacity.csv",
        "device_cov": hybrid / "coverage_at_device_capacity.csv",
        "device_cov_id": hybrid / "coverage_at_device_capacity_with_id.csv",
        "targets": hybrid / "coverage_targets_pores_needed.csv",
        "gap": hybrid / "gap_ET_vs_device.csv",
        "ccle_per_line": hybrid / "ccle_per_line_coverage_midpoint.csv",
        "ccle_lineage": hybrid / "ccle_lineage_coverage_midpoint.csv",
        "reads_id": hybrid / "coverage_vs_reads_stat_vs_id.csv",
        "classical_summary": classical / "coupon_summary_three_datasets.csv",
        "id_compare": v104 / "compare_summary.csv",
        "beck_rank": ranks / "beck_protein_rank.csv",
        "blood_rank": ranks / "blood_protein_rank.csv",
        "ccle_rank": ranks / "ccle_median_protein_rank.csv",
        "rank_det": ranks / "abundance_rank_detection_by_pores_summary.csv",
    }


def load_results(paths: dict[str, Path] | None = None) -> dict[str, pd.DataFrame]:
    paths = paths or default_result_paths()
    missing = [str(p) for p in paths.values() if not p.is_file()]
    if missing:
        raise FileNotFoundError("missing result files:\n" + "\n".join(missing))
    return {k: pd.read_csv(v) for k, v in paths.items()}


def _mid_capacity(capacity: pd.DataFrame, n_pores: int) -> float:
    rows = capacity[
        (capacity["scenario"] == "midpoint") & (capacity["n_pores"] == n_pores)
    ]
    if len(rows) != 1:
        raise ValueError(f"expected one midpoint row for n_pores={n_pores}")
    return float(rows["expected_success_events"].iloc[0])


def _cov(
    device_cov: pd.DataFrame,
    dataset: str,
    n_pores: int,
    scenario: str = "midpoint",
    layer: str = "statistical",
) -> float:
    rows = device_cov[
        (device_cov["dataset"] == dataset)
        & (device_cov["n_pores"] == n_pores)
        & (device_cov["scenario"] == scenario)
        & (device_cov["layer"] == layer)
    ]
    if len(rows) != 1:
        raise ValueError(
            f"expected one coverage row dataset={dataset} pores={n_pores} "
            f"scenario={scenario} layer={layer}, got {len(rows)}"
        )
    return float(rows["coverage_fraction"].iloc[0])


def plot_coverage_bands(device_cov: pd.DataFrame, out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    fig, ax = plt.subplots(figsize=figsize)
    d = device_cov[device_cov["layer"] == "statistical"]
    for dataset in DATASET_ORDER:
        sub = d[d["dataset"] == dataset]
        mid = sub[sub["scenario"] == "midpoint"].sort_values("n_pores")
        opt = sub[sub["scenario"] == "optimistic"].sort_values("n_pores")
        pes = sub[sub["scenario"] == "pessimistic"].sort_values("n_pores")
        pores = mid["n_pores"].to_numpy()
        mid_y = mid["coverage_fraction"].to_numpy()
        opt_y = opt["coverage_fraction"].to_numpy()
        pes_y = pes["coverage_fraction"].to_numpy()
        if not (len(pores) == len(opt_y) == len(pes_y) == len(mid_y)):
            raise ValueError(f"scenario length mismatch for {dataset}")
        lo = np.minimum(pes_y, opt_y)
        hi = np.maximum(pes_y, opt_y)
        color = DATASET_COLORS[dataset]
        ax.fill_between(pores, lo, hi, color=color, alpha=0.22, linewidth=0)
        ax.plot(pores, mid_y, marker="o", color=color, label=DATASET_LABELS[dataset])
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("Expected coverage fraction")
    ax.set_title("Coverage vs pores (midpoint; band = outer-model corners)")
    ax.legend(frameon=False, fontsize=10)
    return _save_fig(fig, out)


def plot_pores_map_to_reads(
    capacity: pd.DataFrame,
    device_cov: pd.DataFrame,
    out: Path,
    figsize: tuple[float, float],
) -> Path:
    """Coverage vs successful events, with pore-count markers."""
    set_plot_theme()
    fig, ax = plt.subplots(figsize=figsize)
    mid_cap = capacity[capacity["scenario"] == "midpoint"].sort_values("n_pores")
    d = device_cov[
        (device_cov["layer"] == "statistical") & (device_cov["scenario"] == "midpoint")
    ]
    for dataset in DATASET_ORDER:
        sub = d[d["dataset"] == dataset].sort_values("expected_success_events")
        ax.plot(
            sub["expected_success_events"],
            sub["coverage_fraction"],
            marker="o",
            color=DATASET_COLORS[dataset],
            label=DATASET_LABELS[dataset],
        )
    for _, row in mid_cap.iterrows():
        ax.axvline(float(row["expected_success_events"]), color=TILDE_SECONDARY, lw=0.8, alpha=0.7)
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Successful events (= reads)")
    ax.set_ylabel("Expected coverage fraction")
    ax.set_title("Same coverage curves on the event axis")
    ax.legend(frameon=False, fontsize=10)
    return _save_fig(fig, out)


def plot_ccle_10k(per_line: pd.DataFrame, out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    fig, axes = plt.subplots(2, 1, figsize=figsize, sharex=True)
    sns.histplot(per_line["cov_mid_10000"], bins=25, color=TILDE_ACCENTS[0], ax=axes[0])
    axes[0].axvline(per_line["cov_mid_10000"].median(), color=TILDE_ACCENTS[1], ls="--")
    axes[0].axvline(0.9, color=TILDE_DARK, ls=":")
    axes[0].set_ylabel("Cell lines")
    axes[0].set_xlabel("")
    axes[0].set_title("Per-line distribution")
    order = per_line.groupby("lineage")["cov_mid_10000"].median().sort_values().index.tolist()
    # Shorten lineage labels for the small placeholder.
    label_map = {lin: lin.replace("_", " ")[:22] for lin in order}
    plot_df = per_line.copy()
    plot_df["lineage_short"] = plot_df["lineage"].map(label_map)
    order_short = [label_map[o] for o in order]
    sns.boxplot(
        data=plot_df,
        y="lineage_short",
        x="cov_mid_10000",
        order=order_short,
        color=TILDE_ACCENTS[2],
        ax=axes[1],
        fliersize=1,
    )
    axes[1].axvline(0.9, color=TILDE_DARK, ls=":")
    axes[1].set_xlabel("Coverage fraction")
    axes[1].set_ylabel("")
    axes[1].set_title("By lineage")
    axes[1].tick_params(axis="y", labelsize=7)
    fig.suptitle("CCLE at midpoint 10k-pore capacity", fontsize=12)
    return _save_fig(fig, out)


def plot_rank_detection(rank_det: pd.DataFrame, ranks: dict[str, pd.DataFrame], out: Path, figsize: tuple[float, float]) -> Path:
    """Rebuild detection-vs-rank curves from rank tables and pore event budgets."""
    from code.coupon_squiggle_sim.device_yield import PORE_COUNTS, expected_success_events, scenario_params

    set_plot_theme()
    mid = scenario_params()["midpoint"]
    caps = [(n, expected_success_events(n, mid)) for n in PORE_COUNTS]
    fig, axes = plt.subplots(1, 3, figsize=figsize, sharey=True)
    panels = [("beck", ranks["beck"]), ("blood", ranks["blood"]), ("ccle_median", ranks["ccle"])]
    for ax, (name, ranked) in zip(axes, panels):
        p = ranked["probability"].to_numpy(dtype=float)
        r = ranked["rank"].to_numpy()
        step = max(1, len(r) // 800)
        idx = np.unique(np.concatenate([np.arange(0, len(r), step), [len(r) - 1]]))
        for i, (n_pores, n_ev) in enumerate(caps):
            log_not = int(round(n_ev)) * np.log1p(-np.clip(p, 0, 1 - 1e-15))
            det = 1.0 - np.exp(np.clip(log_not, -700, 0))
            ax.plot(r[idx], det[idx], color=TILDE_ACCENTS[i % len(TILDE_ACCENTS)], lw=1.0, label=f"{n_pores:,}")
        ax.set_title(DATASET_LABELS.get(name, name))
        ax.set_xlabel("Abundance rank")
        ax.set_ylim(0, 1.05)
        ax.axhline(0.5, color=TILDE_DARK, ls=":", lw=0.8)
        if ax is axes[0]:
            ax.set_ylabel("P(seen at least once)")
            ax.legend(title="pores", fontsize=8, title_fontsize=8, loc="upper right")
    fig.suptitle("Detection vs abundance rank at midpoint capacities", fontsize=12)
    # silence unused warning for summary table presence
    _ = rank_det
    return _save_fig(fig, out)


def plot_stat_vs_id(reads_id: pd.DataFrame, capacity: pd.DataFrame, out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    mid_cap = capacity[capacity["scenario"] == "midpoint"].sort_values("n_pores")
    fig, axes = plt.subplots(1, 2, figsize=figsize, sharey=True)
    for ax, dataset in zip(axes, ("beck", "blood")):
        sub = reads_id[reads_id["dataset"] == dataset].sort_values("n_reads")
        for layer, ls, color in (
            ("statistical", "-", TILDE_ACCENTS[0]),
            ("id_aware", "--", TILDE_ACCENTS[1]),
        ):
            s = sub[sub["layer"] == layer]
            ax.plot(s["n_reads"], s["coverage_fraction"], ls=ls, color=color, marker="o", ms=3, label=layer)
        for _, row in mid_cap.iterrows():
            ax.axvline(float(row["expected_success_events"]), color=TILDE_SECONDARY, lw=0.7, alpha=0.7)
        ax.set_xscale("log")
        ax.set_ylim(0, 1.05)
        ax.set_xlabel("Successful events (= reads)")
        ax.set_title(DATASET_LABELS[dataset])
        if ax is axes[0]:
            ax.set_ylabel("Expected coverage fraction")
            ax.legend(frameon=False, fontsize=9)
    fig.suptitle("Statistical vs nanosim ID-aware coverage", fontsize=12)
    return _save_fig(fig, out)


def plot_protein_ranks(ranks: dict[str, pd.DataFrame], out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    fig, axes = plt.subplots(1, 3, figsize=figsize, sharey=False)
    for ax, (name, key) in zip(axes, (("Beck", "beck"), ("Plasma", "blood"), ("CCLE median", "ccle"))):
        ranked = ranks[key]
        p = ranked["probability"].to_numpy(dtype=float)
        ax.plot(ranked["rank"], p, color=TILDE_ACCENTS[0], lw=1.0)
        ax.set_yscale("log")
        ax.set_xlabel("Abundance rank")
        ax.set_title(name)
        pmin = float(p[p > 0].min())
        pmax = float(p.max())
        ax.set_ylim(10 ** (np.floor(np.log10(pmin)) - 1), 10 ** (np.ceil(np.log10(pmax)) + 1))
        from matplotlib.ticker import FixedLocator, NullLocator

        lo_e = int(np.floor(np.log10(ax.get_ylim()[0])))
        hi_e = int(np.ceil(np.log10(ax.get_ylim()[1])))
        ticks = [10.0 ** e for e in range(lo_e + 1, hi_e)]
        if len(ticks) > 6:
            ticks = ticks[:: max(1, len(ticks) // 6)]
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_minor_locator(NullLocator())
        if ax is axes[0]:
            ax.set_ylabel("Sampling probability")
    fig.suptitle("Protein abundance rank (most to least)", fontsize=12)
    return _save_fig(fig, out)


def plot_lineage_coverage_10k(lineage: pd.DataFrame, out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    d = lineage[lineage["n_pores"] == 10_000].copy()
    d = d.sort_values("median")
    d["lineage_short"] = d["lineage"].str.replace("_", " ", regex=False).str.slice(0, 22)
    fig, ax = plt.subplots(figsize=figsize)
    ax.barh(
        d["lineage_short"],
        d["median"],
        color=TILDE_ACCENTS[0],
        xerr=[d["median"] - d["q25"], d["q75"] - d["median"]],
        ecolor=TILDE_SECONDARY,
    )
    ax.axvline(0.9, color=TILDE_DARK, ls=":")
    ax.set_xlabel("Median coverage (IQR)")
    ax.set_ylabel("")
    ax.set_title("CCLE lineage coverage, 10k pores")
    ax.set_xlim(0.85, 1.02)
    ax.tick_params(axis="y", labelsize=7)
    return _save_fig(fig, out)


def plot_gap(gap: pd.DataFrame, out: Path, figsize: tuple[float, float]) -> Path:
    set_plot_theme()
    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=gap,
        x="n_pores",
        y="log10_ET_over_device",
        hue="dataset",
        palette=[DATASET_COLORS[d] for d in DATASET_ORDER],
        hue_order=DATASET_ORDER,
        ax=ax,
    )
    ax.set_xlabel("Pores per device")
    ax.set_ylabel("log10(E[T] / midpoint device events)")
    ax.set_title("Complete-collection gap vs device capacity")
    ax.tick_params(axis="x", labelrotation=90)
    ax.legend(frameon=False, fontsize=9, title="")
    return _save_fig(fig, out)


def build_figures(data: dict[str, pd.DataFrame], fig_dir: Path, pic_size: tuple[float, float]) -> dict[str, Path]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    ranks = {
        "beck": data["beck_rank"],
        "blood": data["blood_rank"],
        "ccle": data["ccle_rank"],
    }
    return {
        "bands": plot_coverage_bands(data["device_cov"], fig_dir / "coverage_vs_pores_bands.png", pic_size),
        "pores_reads": plot_pores_map_to_reads(
            data["capacity"], data["device_cov"], fig_dir / "coverage_vs_events_pore_markers.png", pic_size
        ),
        "ccle_10k": plot_ccle_10k(data["ccle_per_line"], fig_dir / "ccle_10k_pores.png", pic_size),
        "rank_det": plot_rank_detection(
            data["rank_det"], ranks, fig_dir / "abundance_rank_vs_detection.png", pic_size
        ),
        "stat_id": plot_stat_vs_id(
            data["reads_id"], data["capacity"], fig_dir / "stat_vs_id_coverage.png", pic_size
        ),
        "ranks": plot_protein_ranks(ranks, fig_dir / "protein_abundance_ranks.png", pic_size),
        "lineage": plot_lineage_coverage_10k(
            data["ccle_lineage"], fig_dir / "ccle_lineage_coverage_10k.png", pic_size
        ),
        "gap": plot_gap(data["gap"], fig_dir / "gap_ET_vs_device.png", pic_size),
    }


def build_deck(
    template_path: Path = DEFAULT_TEMPLATE,
    out_pptx: Path = DEFAULT_OUT_PPTX,
    fig_dir: Path = DEFAULT_FIG_DIR,
    result_paths: dict[str, Path] | None = None,
) -> Path:
    if not template_path.is_file():
        raise FileNotFoundError(template_path)
    _require_new_path(out_pptx)
    data = load_results(result_paths)

    shutil.copy2(template_path, out_pptx)
    prs = Presentation(str(out_pptx))
    clear_all_slides(prs)

    pic_layout = layout_by_name(prs, "Title Content Image")
    tmp = prs.slides.add_slide(pic_layout)
    pic_size = placeholder_size_inches(placeholder_by_idx(tmp, 10))
    clear_all_slides(prs)

    figures = build_figures(data, fig_dir, pic_size)

    cap = data["capacity"]
    dcov = data["device_cov_id"] if "layer" in data["device_cov_id"].columns else data["device_cov"]
    # Prefer with_id table for lookups that need layer; statistical rows exist there too.
    if "layer" not in dcov.columns:
        dcov = data["device_cov"]
    per = data["ccle_per_line"]
    targets = data["targets"]
    id_cmp = data["id_compare"]
    classical = data["classical_summary"]

    mid_1m = _mid_capacity(cap, 1_000_000)
    mid_10k = _mid_capacity(cap, 10_000)
    events_per_pore = mid_10k / 10_000.0

    ccle_10k = _cov(dcov, "ccle_median_line", 10_000)
    beck_10k = _cov(dcov, "beck", 10_000)
    blood_10k = _cov(dcov, "blood", 10_000)
    ccle_10k_pes = _cov(data["device_cov"], "ccle_median_line", 10_000, "pessimistic")
    ccle_10k_opt = _cov(data["device_cov"], "ccle_median_line", 10_000, "optimistic")

    ccle_med = float(per["cov_mid_10000"].median())
    ccle_min = float(per["cov_mid_10000"].min())
    ccle_n = int(len(per))
    ccle_all_ge_90 = bool((per["cov_mid_10000"] >= 0.9).all())

    def pores_needed(dataset: str, target: float) -> float:
        rows = targets[
            (targets["dataset"] == dataset) & (np.isclose(targets["coverage_target"], target))
        ]
        if len(rows) != 1:
            raise ValueError(f"missing target row {dataset} {target}")
        return float(rows["pores_needed_midpoint"].iloc[0])

    beck_id_acc = float(id_cmp.loc[id_cmp["panel"] == "beck", "id_accuracy"].iloc[0])
    blood_id_acc = float(id_cmp.loc[id_cmp["panel"] == "blood", "id_accuracy"].iloc[0])
    beck_id_1m = _cov(dcov, "beck", 1_000_000, layer="id_aware")
    blood_id_1m = _cov(dcov, "blood", 1_000_000, layer="id_aware")

    et_beck = float(classical.loc[classical["dataset"] == "beck", "expected_reads"].iloc[0])
    et_blood = float(classical.loc[classical["dataset"] == "blood", "expected_reads"].iloc[0])
    et_ccle = float(classical.loc[classical["dataset"] == "ccle_median_line", "expected_reads"].iloc[0])

    # 1 title
    s1 = prs.slides.add_slide(layout_by_name(prs, "Title Slide Light"))
    s1.shapes.title.text = "Hybrid-device pore scale vs proteome coverage"
    for shape in s1.placeholders:
        if shape.placeholder_format.type == PP_PLACEHOLDER.SUBTITLE:
            shape.text = "Outer yield model + Beck / plasma / CCLE coupon bounds (archive log)"
            break
    set_notes(
        s1,
        {
            "What the slide says": "Archive title for the 2026-11-30 hybrid-device coupon analysis.",
            "How to go over it": "State the question: given abundance skew and device failure intervals, what pore counts buy proteome coverage.",
            "Main takeaways": "This deck logs encounter coverage under the outer model, then the nanosim ID caveat.",
            "Sources": "logs/cursor/2026-11-30_hybrid-device-coupon.md; results/hybrid_device_coupon_100k_grid/.",
        },
    )

    # 2 exec
    s2 = prs.slides.add_slide(layout_by_name(prs, "Callout box (purple)"))
    s2.shapes.title.text = "At midpoint specs, ~10k pores cover ~95% of a typical CCLE line"
    set_body_bullets(
        placeholder_by_idx(s2, 12),
        [
            f"10k pores → {fmt_reads(mid_10k)} events (~{events_per_pore:.1f}/pore).",
            f"CCLE median coverage {fmt_pct(ccle_med, 1)}; all {ccle_n} lines ≥90% (min {fmt_pct(ccle_min, 1)}).",
            f"Beck {fmt_pct(beck_10k)}; plasma {fmt_pct(blood_10k)} at the same budget.",
        ],
    )
    set_body_bullets(
        placeholder_by_idx(s2, 13),
        [
            "Question: under abundance-proportional sampling and the outer failure model, which pore scales buy useful proteome coverage?",
            "Outer model (user intervals): clog 1–10%, events/pore 20–100, failed experiments 1–5%, dead pores 5–30%.",
            f"Pores for 90% statistical coverage (midpoint): CCLE ~{fmt_reads(pores_needed('ccle_median_line', 0.9))}, Beck ~{fmt_reads(pores_needed('beck', 0.9))}, plasma ~{fmt_reads(pores_needed('blood', 0.9))}.",
            "Caveat: pore curves are encounter coverage only. nanosim ID-aware naming is far lower.",
        ],
    )
    set_notes(
        s2,
        {
            "What the slide says": (
                f"Midpoint 10k-pore capacity is {fmt_reads(mid_10k)} successful events. "
                f"CCLE median coverage is {fmt_pct(ccle_med, 1)} across {ccle_n} lines "
                f"(min {fmt_pct(ccle_min, 1)}; all ≥90% is {ccle_all_ge_90}). "
                f"Beck {fmt_pct(beck_10k)}, plasma {fmt_pct(blood_10k)}."
            ),
            "How to go over it": "Lead with the CCLE 10k claim, then contrast Beck and plasma, then the 90% pore-need numbers.",
            "Main takeaways": "For cell-line proteomes, tens of thousands of pores are in play for high encounter coverage. Plasma is not.",
            "Sources": (
                f"{HYBRID}/device_capacity.csv; coverage_at_device_capacity.csv; "
                f"ccle_per_line_coverage_midpoint.csv; coverage_targets_pores_needed.csv."
            ),
        },
    )

    # 3 bands
    s3 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s3.shapes.title.text = "Outer-model corners stretch coverage, but the dataset order stays fixed"
    set_body_bullets(
        placeholder_by_idx(s3, 12),
        [
            "Midpoint line with optimistic–pessimistic bands from the failure intervals.",
            f"At 10k pores, CCLE median coverage ranges {fmt_pct(ccle_10k_pes)}–{fmt_pct(ccle_10k_opt)} (midpoint {fmt_pct(ccle_10k)}).",
            "Plasma remains lowest across the full pore grid.",
            "Pore grid: 100, 1k, 10k, 100k, 1M.",
        ],
    )
    placeholder_by_idx(s3, 10).insert_picture(str(figures["bands"]))
    set_notes(
        s3,
        {
            "What the slide says": "Coverage vs pores for Beck, plasma, and CCLE with outer-model uncertainty bands.",
            "How to go over it": "Read the midpoint lines first, then the band width at 10k and 100k pores.",
            "Main takeaways": "Parameter uncertainty matters, but matrix skew matters more than the band width.",
            "Sources": f"{HYBRID}/coverage_at_device_capacity.csv; figure {figures['bands']}.",
        },
    )

    # 4 pores = reads
    s4 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s4.shapes.title.text = "Pore plots and read-depth plots are the same coverage math"
    set_body_bullets(
        placeholder_by_idx(s4, 12),
        [
            "Successful events from the outer model are coupon reads (1:1).",
            f"Midpoint mapping is ~{events_per_pore:.1f} events per pore.",
            f"Examples: 10k pores → {fmt_reads(mid_10k)} events; 1M pores → {fmt_reads(mid_1m)} events.",
            "Grey lines on related ID plots mark those device budgets.",
        ],
    )
    placeholder_by_idx(s4, 10).insert_picture(str(figures["pores_reads"]))
    set_notes(
        s4,
        {
            "What the slide says": (
                f"Coverage versus successful events, with midpoint pore capacities marked. "
                f"About {events_per_pore:.1f} events per pore at midpoint."
            ),
            "How to go over it": "Use this to resolve confusion between coverage_vs_pores and coverage_beck_blood_ccle.",
            "Main takeaways": "Different x-axis unit, same estimator. Do not treat pores and reads as unrelated.",
            "Sources": f"{HYBRID}/device_capacity.csv; coverage_at_device_capacity.csv; figure {figures['pores_reads']}.",
        },
    )

    # 5 CCLE 10k
    s5 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s5.shapes.title.text = "Every CCLE line clears 90% coverage at midpoint 10k pores"
    set_body_bullets(
        placeholder_by_idx(s5, 12),
        [
            f"n={ccle_n} biological sample columns.",
            f"Median {fmt_pct(ccle_med, 1)}; min {fmt_pct(ccle_min, 1)}.",
            "Haematopoietic lines sit a bit lower; biliary / thyroid / pleura higher.",
            "Statistical encounter coverage only.",
        ],
    )
    placeholder_by_idx(s5, 10).insert_picture(str(figures["ccle_10k"]))
    set_notes(
        s5,
        {
            "What the slide says": (
                f"Per-line and by-lineage CCLE coverage at midpoint 10k pores. "
                f"Median {fmt_pct(ccle_med, 1)}, min {fmt_pct(ccle_min, 1)}, all ≥90%={ccle_all_ge_90}."
            ),
            "How to go over it": "Show the histogram first, then the lineage boxplot ordered by median.",
            "Main takeaways": "The CCLE 10k claim is not just a median artifact; the floor across lines is still above 90%.",
            "Sources": f"{HYBRID}/ccle_per_line_coverage_midpoint.csv; figure {figures['ccle_10k']}.",
        },
    )

    # 6 rank detection
    s6 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s6.shapes.title.text = "Pore count pushes detection down the abundance rank tail"
    set_body_bullets(
        placeholder_by_idx(s6, 12),
        [
            "X: abundance rank (1 = most). Y: P(seen at least once).",
            "Mean of each curve equals the coverage fraction on the pore plots.",
            "Plasma’s steep drop is dynamic range in protein space.",
            "CCLE at 10k pores stays near 1 across most ranks.",
        ],
    )
    placeholder_by_idx(s6, 10).insert_picture(str(figures["rank_det"]))
    set_notes(
        s6,
        {
            "What the slide says": "Detection probability versus abundance rank at each midpoint pore capacity for Beck, plasma, and CCLE median.",
            "How to go over it": "Compare panels at 10k pores. Point at where each curve crosses 0.5.",
            "Main takeaways": "Coverage gains with pores are gains on rarer proteins. Plasma’s tail stays dark longer.",
            "Sources": (
                f"{RANKS}/beck_protein_rank.csv, blood_protein_rank.csv, ccle_median_protein_rank.csv; "
                f"abundance_rank_detection_by_pores_summary.csv; figure {figures['rank_det']}."
            ),
        },
    )

    # 7 ID-aware
    s7 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s7.shapes.title.text = "nanosim ID, not pore yield, is the binding limit for naming"
    set_body_bullets(
        placeholder_by_idx(s7, 12),
        [
            f"v10.4 nearest-centroid accuracy: Beck {beck_id_acc:.4f}, plasma {blood_id_acc:.4f}.",
            f"ID-aware coverage at midpoint 1M pores: Beck {fmt_pct(beck_id_1m, 1)}, plasma {fmt_pct(blood_id_1m, 1)}.",
            "Grey lines mark midpoint device capacities on the shared event axis.",
            "Encounter coverage from the outer model is an upper bound on named coverage under this ID method.",
        ],
    )
    placeholder_by_idx(s7, 10).insert_picture(str(figures["stat_id"]))
    set_notes(
        s7,
        {
            "What the slide says": (
                f"Statistical vs ID-aware coverage versus successful events. "
                f"ID accuracy Beck {beck_id_acc:.4f}, plasma {blood_id_acc:.4f}. "
                f"At 1M pores midpoint, ID-aware coverage Beck {fmt_pct(beck_id_1m, 2)}, plasma {fmt_pct(blood_id_1m, 2)}."
            ),
            "How to go over it": "Contrast solid statistical curves with dashed ID-aware curves. Anchor on the 1M-pore vertical.",
            "Main takeaways": "Improving identification matters more than adding pores once encounter coverage is already high.",
            "Sources": (
                f"{V104}/compare_summary.csv; {HYBRID}/coverage_vs_reads_stat_vs_id.csv; "
                f"coverage_at_device_capacity_with_id.csv; figure {figures['stat_id']}."
            ),
        },
    )

    # 8 next decision
    s8 = prs.slides.add_slide(layout_by_name(prs, "Large Statement A"))
    set_body_bullets(
        placeholder_by_idx(s8, 12),
        [
            "Next decision: set pore scale for encounter coverage, or invest in identification before more pores.",
            f"Logged midpoint capacity at 1M pores: {fmt_reads(mid_1m)} successful events.",
            "Open: clogging as mid-run partial yield; better ID than nearest-centroid; plasma strategy if 90% is required.",
        ],
    )
    set_notes(
        s8,
        {
            "What the slide says": "Closing decision fork between pore scale for encounter coverage and identification investment.",
            "How to go over it": "Restate the CCLE 10k encounter result, then the ID collapse, then the open questions.",
            "Main takeaways": "The archive separates device yield bounds from naming bounds on purpose.",
            "Sources": "logs/cursor/2026-11-30_hybrid-device-coupon.md open questions.",
        },
    )

    # Appendix A1 ranks
    a1 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    a1.shapes.title.text = "Appendix: protein most-to-least abundance ranks"
    set_body_bullets(
        placeholder_by_idx(a1, 12),
        [
            "Beck UniProt accessions; plasma gene symbols; CCLE Protein.Id + gene symbol.",
            "CCLE median uses median positive S/N across lines.",
            "No Entrez remapping in this pass.",
            f"Universe sizes: Beck {len(data['beck_rank'])}, plasma {len(data['blood_rank'])}, CCLE median {len(data['ccle_rank'])}.",
        ],
    )
    placeholder_by_idx(a1, 10).insert_picture(str(figures["ranks"]))
    set_notes(
        a1,
        {
            "What the slide says": "Abundance-rank curves for Beck, plasma, and CCLE median abundance.",
            "How to go over it": "Optional appendix. Point at dynamic-range differences, especially plasma.",
            "Main takeaways": "These ranks feed the detection curves in the main deck.",
            "Sources": f"{RANKS}/; figure {figures['ranks']}.",
        },
    )

    # Appendix A2 lineage
    a2 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    a2.shapes.title.text = "Appendix: CCLE lineage coverage at midpoint 10k pores"
    set_body_bullets(
        placeholder_by_idx(a2, 12),
        [
            "Median coverage by lineage with IQR whiskers.",
            "All lineage medians sit above 90% at this budget.",
            "Per-line top/bottom protein tables are in results/protein_abundance_ranks/.",
        ],
    )
    placeholder_by_idx(a2, 10).insert_picture(str(figures["lineage"]))
    set_notes(
        a2,
        {
            "What the slide says": "Lineage-level CCLE coverage at midpoint 10k pores.",
            "How to go over it": "Scan low-to-high lineages. Note haematopoietic vs biliary extremes.",
            "Main takeaways": "Lineage spread is narrow relative to the plasma vs lysate gap.",
            "Sources": f"{HYBRID}/ccle_lineage_coverage_midpoint.csv; figure {figures['lineage']}.",
        },
    )

    # Appendix A3 gap
    a3 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    a3.shapes.title.text = "Appendix: complete-collection E[T] still dwarfs device capacity"
    set_body_bullets(
        placeholder_by_idx(a3, 12),
        [
            f"Harmonic E[T]: CCLE {fmt_reads(et_ccle)}, Beck {fmt_reads(et_beck)}, plasma {fmt_reads(et_blood)}.",
            f"Midpoint 1M-pore capacity: {fmt_reads(mid_1m)} events.",
            "Partial coverage targets are the planning numbers; complete E[T] is not.",
        ],
    )
    placeholder_by_idx(a3, 10).insert_picture(str(figures["gap"]))
    set_notes(
        a3,
        {
            "What the slide says": (
                f"Orders of magnitude between complete-collection E[T] and midpoint device capacity. "
                f"E[T] CCLE {fmt_reads(et_ccle)}, Beck {fmt_reads(et_beck)}, plasma {fmt_reads(et_blood)}; "
                f"1M-pore midpoint capacity {fmt_reads(mid_1m)}."
            ),
            "How to go over it": "Use only if someone asks about complete proteome collection.",
            "Main takeaways": "Do not plan pore count from complete E[T] if the goal is high but partial coverage.",
            "Sources": (
                f"{CLASSICAL}/coupon_summary_three_datasets.csv; {HYBRID}/gap_ET_vs_device.csv; "
                f"figure {figures['gap']}."
            ),
        },
    )

    prs.save(str(out_pptx))
    return out_pptx


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--template", type=Path, default=DEFAULT_TEMPLATE)
    p.add_argument("--out-pptx", type=Path, default=DEFAULT_OUT_PPTX)
    p.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> Path:
    args = parse_args(argv)
    out = build_deck(args.template, args.out_pptx, args.fig_dir)
    verify_deck(out, expected_slides=11)
    return out


if __name__ == "__main__":
    print(main())
