#!/usr/bin/env python3
"""Coupon-collector comparison: Beck, blood, and CCLE non-normalized TMT S/N."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from . import READ_GRID
from .coupon_stats import coverage_grid, harmonic_coupon_collector
from .load_data import load_beck, load_blood


ROOT = Path(__file__).resolve().parents[2]
OUT_RESULTS = ROOT / "results" / "coupon_collector_compare"
OUT_FIGS = ROOT / "figures" / "coupon_collector_compare"


def _probs_from_abundance(abundance: np.ndarray) -> np.ndarray:
    x = np.asarray(abundance, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    if x.size == 0:
        raise ValueError("no positive abundances")
    return x / x.sum()


def summarize_probs(name: str, probs: np.ndarray) -> dict:
    coupon = harmonic_coupon_collector(probs)
    cov = coverage_grid(probs, READ_GRID)
    row = {
        "dataset": name,
        "n_proteins": coupon["n_proteins"],
        "expected_reads": coupon["expected_reads"],
        "abundance_ratio": coupon["abundance_ratio"],
        "rarest_expected_reads": coupon["rarest_protein_expected_reads"],
    }
    for _, r in cov.iterrows():
        row[f"cov_{int(r['n_reads'])}"] = float(r["coverage_fraction"])
        row[f"n_seen_{int(r['n_reads'])}"] = float(r["expected_proteins_seen"])
    return row, cov.assign(dataset=name)


def beck_blood_summaries() -> tuple[pd.DataFrame, pd.DataFrame]:
    beck = load_beck(ROOT / "data" / "CALC-msb201182-sup-0002.xlsx")
    blood = load_blood(ROOT / "data" / "blood_ms_concentration.xlsx")
    rows = []
    covs = []
    for name, df in (("beck", beck), ("blood", blood)):
        probs = _probs_from_abundance(df["abundance"].to_numpy())
        row, cov = summarize_probs(name, probs)
        rows.append(row)
        covs.append(cov)
    return pd.DataFrame(rows), pd.concat(covs, ignore_index=True)


def ccle_per_line_summaries() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    path = ROOT / "data" / "summed_sn_non_normalized_v1.1.csv"
    raw = pd.read_csv(path)
    meta = {"Protein.Id", "Gene.Symbol", "Description", "Group.ID"}
    pep_cols = [c for c in raw.columns if c.endswith(".Peptides")]
    sample_cols = [c for c in raw.columns if c not in meta and c not in pep_cols]
    biol_cols = [c for c in sample_cols if not c.lower().startswith("bridge_")]

    line_rows = []
    cov_rows = []
    for col in biol_cols:
        vals = raw[col].to_numpy(dtype=float)
        mask = np.isfinite(vals) & (vals > 0)
        if mask.sum() < 10:
            continue
        probs = vals[mask] / vals[mask].sum()
        coupon = harmonic_coupon_collector(probs)
        tenpx = col.rsplit("_", 1)[-1]
        line_rows.append(
            {
                "dataset": "ccle",
                "sample": col,
                "tenpx": tenpx,
                "n_proteins": coupon["n_proteins"],
                "expected_reads": coupon["expected_reads"],
                "abundance_ratio": coupon["abundance_ratio"],
                "rarest_expected_reads": coupon["rarest_protein_expected_reads"],
            }
        )
        for n in READ_GRID:
            from .coupon_stats import exact_coverage

            c = exact_coverage(probs, n)
            cov_rows.append(
                {
                    "dataset": "ccle",
                    "sample": col,
                    "n_reads": n,
                    "coverage_fraction": c["coverage_fraction"],
                    "expected_proteins_seen": c["expected_proteins_seen"],
                    "n_proteins": c["n_proteins"],
                }
            )

    per_line = pd.DataFrame(line_rows)
    per_line_cov = pd.DataFrame(cov_rows)

    # Aggregate CCLE as median across cell lines (primary comparison row)
    agg = {
        "dataset": "ccle_median_line",
        "n_proteins": float(per_line["n_proteins"].median()),
        "expected_reads": float(per_line["expected_reads"].median()),
        "abundance_ratio": float(per_line["abundance_ratio"].median()),
        "rarest_expected_reads": float(per_line["rarest_expected_reads"].median()),
        "n_cell_lines": int(len(per_line)),
        "expected_reads_q25": float(per_line["expected_reads"].quantile(0.25)),
        "expected_reads_q75": float(per_line["expected_reads"].quantile(0.75)),
    }
    cov_agg_rows = []
    for n in READ_GRID:
        sub = per_line_cov[per_line_cov["n_reads"] == n]
        agg[f"cov_{n}"] = float(sub["coverage_fraction"].median())
        agg[f"n_seen_{n}"] = float(sub["expected_proteins_seen"].median())
        cov_agg_rows.append(
            {
                "dataset": "ccle_median_line",
                "n_reads": n,
                "coverage_fraction": float(sub["coverage_fraction"].median()),
                "coverage_q25": float(sub["coverage_fraction"].quantile(0.25)),
                "coverage_q75": float(sub["coverage_fraction"].quantile(0.75)),
                "expected_proteins_seen": float(sub["expected_proteins_seen"].median()),
                "n_proteins": float(sub["n_proteins"].median()),
                "layer": "statistical",
            }
        )
    return per_line, per_line_cov, pd.DataFrame([agg]), pd.DataFrame(cov_agg_rows)


def plot_comparison(
    summary: pd.DataFrame,
    cov_long: pd.DataFrame,
    ccle_cov: pd.DataFrame,
) -> None:
    OUT_FIGS.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="talk")

    # Coverage at fixed depths
    plot_df = cov_long.copy()
    plot_df["n_reads_label"] = plot_df["n_reads"].map(lambda n: f"{n:,}")
    order = [f"{n:,}" for n in READ_GRID]

    fig, ax = plt.subplots(figsize=(12, 6))
    # CCLE ribbon from per-line distribution
    ccle = ccle_cov.copy()
    ccle["n_reads_label"] = ccle["n_reads"].map(lambda n: f"{n:,}")
    ax.fill_between(
        range(len(READ_GRID)),
        ccle.sort_values("n_reads")["coverage_q25"].to_numpy(),
        ccle.sort_values("n_reads")["coverage_q75"].to_numpy(),
        color="tab:green",
        alpha=0.2,
        label="ccle IQR across lines",
    )
    sns.lineplot(
        data=plot_df,
        x="n_reads_label",
        y="coverage_fraction",
        hue="dataset",
        marker="o",
        ax=ax,
        sort=False,
    )
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=30)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Reads")
    ax.set_ylabel("Expected proteome coverage fraction")
    ax.set_title("Coupon-collector coverage: Beck vs blood vs CCLE")
    fig.tight_layout()
    fig.savefig(OUT_FIGS / "coverage_beck_blood_ccle.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Expected reads bar (log)
    s = summary.copy()
    fig, ax = plt.subplots(figsize=(8, 5))
    sns.barplot(data=s, x="dataset", y="expected_reads", ax=ax, color="steelblue")
    ax.set_yscale("log")
    ax.set_ylabel("Harmonic coupon E[T] (reads)")
    ax.set_xlabel("")
    ax.set_title("Expected reads to observe all proteins")
    fig.tight_layout()
    fig.savefig(OUT_FIGS / "expected_reads_beck_blood_ccle.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # CCLE E[T] distribution
    fig, ax = plt.subplots(figsize=(8, 5))
    # loaded separately in main for histogram; placeholder handled by caller


CCLE_LINEAGES = sorted(
    [
        "HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
        "CENTRAL_NERVOUS_SYSTEM",
        "UPPER_AERODIGESTIVE_TRACT",
        "AUTONOMIC_GANGLIA",
        "SOFT_TISSUE",
        "BILIARY_TRACT",
        "URINARY_TRACT",
        "LARGE_INTESTINE",
        "OESOPHAGUS",
        "ENDOMETRIUM",
        "PLEURA",
        "BREAST",
        "CERVIX",
        "PROSTATE",
        "THYROID",
        "STOMACH",
        "PANCREAS",
        "KIDNEY",
        "OVARY",
        "LIVER",
        "LUNG",
        "SKIN",
        "BONE",
        "FIBROBLAST",
    ],
    key=len,
    reverse=True,
)


def parse_ccle_sample(sample: str) -> tuple[str, str]:
    """Split CELL_LINEAGE_TenPxXX into (cell_line, lineage)."""
    tenpx = sample.rsplit("_", 1)[-1]
    if not tenpx.startswith("TenPx"):
        raise ValueError(f"unexpected CCLE sample name: {sample}")
    base = sample.rsplit("_", 1)[0]
    for lin in CCLE_LINEAGES:
        suf = "_" + lin
        if base.endswith(suf):
            return base[: -len(suf)], lin
    parts = base.split("_")
    return "_".join(parts[:-1]), parts[-1]


def annotate_ccle_lines(per_line: pd.DataFrame, per_line_cov: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    parsed = per_line["sample"].map(parse_ccle_sample)
    out = per_line.copy()
    out["cell_line"] = [x[0] for x in parsed]
    out["lineage"] = [x[1] for x in parsed]
    cov = per_line_cov.merge(out[["sample", "cell_line", "lineage"]], on="sample", how="left")
    if cov["lineage"].isna().any():
        raise ValueError("failed to annotate lineage for some CCLE samples")
    return out, cov


def plot_ccle_by_lineage(per_line: pd.DataFrame, per_line_cov: pd.DataFrame) -> None:
    """Facet coverage curves by lineage; one line per cell line, accent = lineage median."""
    from datetime import date

    from .plot_theme import TILDE_ACCENTS, TILDE_DARK, TILDE_LT2, TILDE_SECONDARY, set_plot_theme

    set_plot_theme()
    per, cov = annotate_ccle_lines(per_line, per_line_cov)
    per.to_csv(OUT_RESULTS / "ccle_per_line_coupon_annotated.csv", index=False)

    lin_order = (
        per.groupby("lineage")["expected_reads"].median().sort_values().index.tolist()
    )
    stamp = date.today().isoformat()

    g = sns.FacetGrid(
        cov,
        col="lineage",
        col_wrap=4,
        col_order=lin_order,
        sharex=True,
        sharey=True,
        height=2.0,
        aspect=1.35,
    )

    def _draw(data, color, **kwargs):
        ax = plt.gca()
        for _, sub in data.groupby("sample"):
            sub = sub.sort_values("n_reads")
            ax.plot(
                range(len(READ_GRID)),
                sub["coverage_fraction"].to_numpy(),
                color=TILDE_ACCENTS[3],
                alpha=0.4,
                lw=1.0,
            )
        med = data.groupby("n_reads", sort=True)["coverage_fraction"].median()
        ax.plot(range(len(READ_GRID)), med.to_numpy(), color=TILDE_ACCENTS[0], lw=2.0)
        ax.set_xticks(range(len(READ_GRID)))
        ax.set_xticklabels([f"{n:,}" for n in READ_GRID], rotation=90, fontsize=12)
        ax.set_ylim(0, 1.05)
        ax.tick_params(axis="both", direction="in", colors=TILDE_DARK, labelsize=12)

    g.map_dataframe(_draw)
    g.set_axis_labels("Reads", "Coverage")
    g.set_titles(col_template="{col_name}", size=12)
    g.fig.suptitle(
        "CCLE coupon-collector coverage by cell line with lineage median",
        y=1.01,
        fontsize=12,
        color=TILDE_DARK,
    )
    facet_path = OUT_FIGS / f"{stamp}_ccle_coverage_by_lineage_facets.png"
    if facet_path.exists():
        raise FileExistsError(facet_path)
    g.savefig(facet_path, dpi=600)
    plt.close("all")

    et_path = OUT_FIGS / f"{stamp}_ccle_expected_reads_by_lineage.png"
    if et_path.exists():
        raise FileExistsError(et_path)
    fig, ax = plt.subplots(figsize=(11, 8))
    ax.set_facecolor(TILDE_LT2)
    sns.boxplot(
        data=per,
        x="lineage",
        y="expected_reads",
        order=lin_order,
        ax=ax,
        fliersize=0,
        boxprops={"edgecolor": TILDE_DARK, "facecolor": TILDE_LT2},
        whiskerprops={"color": TILDE_DARK},
        capprops={"color": TILDE_DARK},
        medianprops={"color": TILDE_ACCENTS[0], "linewidth": 1.5},
    )
    sns.stripplot(
        data=per,
        x="lineage",
        y="expected_reads",
        order=lin_order,
        ax=ax,
        size=4,
        alpha=0.65,
        color=TILDE_ACCENTS[0],
        jitter=0.25,
    )
    ax.set_yscale("log")
    ax.set_xlabel("Lineage")
    ax.set_ylabel("Harmonic coupon E[T] (reads)")
    ax.set_title("CCLE per-cell-line coupon E[T] by lineage")
    ax.tick_params(axis="x", labelrotation=90, direction="in", colors=TILDE_DARK)
    ax.tick_params(axis="y", direction="in", colors=TILDE_DARK)
    ax.grid(True, axis="y", color=TILDE_SECONDARY, alpha=0.35, linewidth=0.8)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(et_path, dpi=600, format="png")
    plt.close(fig)


def plot_ccle_et_hist(per_line: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    sns.histplot(per_line["expected_reads"], bins=40, ax=ax, log_scale=True)
    ax.axvline(per_line["expected_reads"].median(), color="crimson", ls="--", label="median")
    ax.set_xlabel("Harmonic coupon E[T] (reads)")
    ax.set_ylabel("CCLE cell lines")
    ax.set_title("CCLE per-line coupon E[T] distribution")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT_FIGS / "ccle_expected_reads_hist.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_n_proteins(summary: pd.DataFrame, per_line: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    rows = summary[["dataset", "n_proteins"]].copy()
    sns.barplot(data=rows, x="dataset", y="n_proteins", ax=ax, color="darkorange")
    ax.set_ylabel("Proteins in sampling universe")
    ax.set_xlabel("")
    ax.set_title("Protein count used for coupon collector")
    fig.tight_layout()
    fig.savefig(OUT_FIGS / "n_proteins_beck_blood_ccle.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    OUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    print("Computing Beck and blood...", flush=True)
    bb_summary, bb_cov = beck_blood_summaries()

    print("Computing CCLE per cell line...", flush=True)
    per_line, per_line_cov, ccle_agg, ccle_cov_agg = ccle_per_line_summaries()
    per_line.to_csv(OUT_RESULTS / "ccle_per_line_coupon.csv", index=False)
    per_line_cov.to_csv(OUT_RESULTS / "ccle_per_line_coverage.csv", index=False)

    # Comparison summary: beck, blood, ccle median line
    summary = pd.concat(
        [bb_summary, ccle_agg.drop(columns=[c for c in ccle_agg.columns if c.startswith("expected_reads_q")], errors="ignore")],
        ignore_index=True,
        sort=False,
    )
    # ensure consistent columns for beck/blood vs ccle
    summary.to_csv(OUT_RESULTS / "coupon_summary_three_datasets.csv", index=False)

    # Long coverage for plotting: beck/blood + ccle median
    cov_long = pd.concat(
        [
            bb_cov[["dataset", "n_reads", "coverage_fraction", "expected_proteins_seen", "n_proteins"]],
            ccle_cov_agg[
                ["dataset", "n_reads", "coverage_fraction", "expected_proteins_seen", "n_proteins"]
            ],
        ],
        ignore_index=True,
    )
    cov_long.to_csv(OUT_RESULTS / "coverage_long_three_datasets.csv", index=False)
    ccle_cov_agg.to_csv(OUT_RESULTS / "ccle_median_coverage.csv", index=False)

    plot_comparison(summary, cov_long, ccle_cov_agg)
    plot_ccle_et_hist(per_line)
    plot_n_proteins(summary, per_line)
    plot_ccle_by_lineage(per_line, per_line_cov)

    # Compact JSON for docs/quick view
    slim = summary[
        ["dataset", "n_proteins", "expected_reads", "abundance_ratio"]
        + [f"cov_{n}" for n in READ_GRID]
    ].copy()
    (OUT_RESULTS / "coupon_summary_three_datasets.json").write_text(
        slim.to_json(orient="records", indent=2)
    )

    print(slim.to_string(index=False), flush=True)
    print(f"Wrote tables to {OUT_RESULTS}", flush=True)
    print(f"Wrote figures to {OUT_FIGS}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
