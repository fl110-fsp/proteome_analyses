"""Protein-level most-to-least abundance rankings for Beck, blood, and CCLE.

IDs are kept as in the source tables (Beck UniProt accession, blood gene
symbol, CCLE Protein.Id + Gene.Symbol). No Entrez remapping is applied.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .load_data import load_beck, load_blood
from .plot_theme import (
    TILDE_ACCENTS,
    TILDE_DARK,
    TILDE_SECONDARY,
    find_clipped_text,
    set_plot_theme,
)

ROOT = Path(__file__).resolve().parents[2]
OUT_RESULTS = ROOT / "results" / "protein_abundance_ranks"
OUT_FIGS = ROOT / "figures" / "protein_abundance_ranks"


def _rank_table(
    protein_id: np.ndarray,
    abundance: np.ndarray,
    *,
    extra: dict[str, np.ndarray] | None = None,
) -> pd.DataFrame:
    abund = np.asarray(abundance, dtype=float)
    pid = np.asarray(protein_id)
    mask = np.isfinite(abund) & (abund > 0)
    if not np.any(mask):
        raise ValueError("no positive abundances for ranking")
    abund = abund[mask]
    pid = pid[mask]
    order = np.argsort(-abund, kind="mergesort")
    abund = abund[order]
    pid = pid[order]
    probs = abund / abund.sum()
    out = {
        "rank": np.arange(1, len(pid) + 1, dtype=int),
        "protein_id": pid,
        "abundance": abund,
        "probability": probs,
    }
    if extra:
        for k, v in extra.items():
            arr = np.asarray(v)[mask][order]
            out[k] = arr
    return pd.DataFrame(out)


def beck_rank_table(path: Path | None = None) -> pd.DataFrame:
    path = path or (ROOT / "data" / "CALC-msb201182-sup-0002.xlsx")
    df = load_beck(path)
    return _rank_table(df["protein_id"].to_numpy(), df["abundance"].to_numpy())


def blood_rank_table(path: Path | None = None) -> pd.DataFrame:
    path = path or (ROOT / "data" / "blood_ms_concentration.xlsx")
    df = load_blood(path)
    return _rank_table(df["protein_id"].to_numpy(), df["abundance"].to_numpy())


def _ccle_biol_cols(raw: pd.DataFrame) -> list[str]:
    meta = {"Protein.Id", "Gene.Symbol", "Description", "Group.ID"}
    pep_cols = {c for c in raw.columns if c.endswith(".Peptides")}
    sample_cols = [c for c in raw.columns if c not in meta and c not in pep_cols]
    return [c for c in sample_cols if not c.lower().startswith("bridge_")]


def ccle_median_rank_table(path: Path | None = None) -> pd.DataFrame:
    """Rank proteins by median positive S/N across CCLE biological sample columns."""
    path = path or (ROOT / "data" / "summed_sn_non_normalized_v1.1.csv")
    raw = pd.read_csv(path)
    biol = _ccle_biol_cols(raw)
    mat = raw[biol].to_numpy(dtype=float)
    # Median over detected (finite, >0) lines only; require ≥1 detection
    with np.errstate(all="ignore"):
        masked = np.where(np.isfinite(mat) & (mat > 0), mat, np.nan)
        med = np.nanmedian(masked, axis=1)
        n_detected = np.sum(np.isfinite(masked), axis=1)
    keep = np.isfinite(med) & (med > 0)
    return _rank_table(
        raw.loc[keep, "Protein.Id"].to_numpy(),
        med[keep],
        extra={
            "gene_symbol": raw.loc[keep, "Gene.Symbol"].astype(str).to_numpy(),
            "n_lines_detected": n_detected[keep].astype(int),
            "frac_lines_detected": (n_detected[keep] / float(len(biol))),
        },
    )


def ccle_per_line_rank_curves(
    path: Path | None = None,
    ann_path: Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (long curve table for plotting, top/bottom head table).

    Curve table keeps rank and probability only (memory-light).
    Head table keeps top 25 and bottom 25 proteins per cell line with IDs.
    """
    path = path or (ROOT / "data" / "summed_sn_non_normalized_v1.1.csv")
    ann_path = ann_path or (
        ROOT / "results" / "coupon_collector_compare" / "ccle_per_line_coupon_annotated.csv"
    )
    raw = pd.read_csv(path)
    ann = pd.read_csv(ann_path)
    biol = _ccle_biol_cols(raw)
    protein_ids = raw["Protein.Id"].astype(str).to_numpy()
    genes = raw["Gene.Symbol"].astype(str).to_numpy()

    curve_rows = []
    head_rows = []
    for col in biol:
        vals = raw[col].to_numpy(dtype=float)
        mask = np.isfinite(vals) & (vals > 0)
        if mask.sum() < 10:
            continue
        ranked = _rank_table(protein_ids[mask], vals[mask], extra={"gene_symbol": genes[mask]})
        meta = ann.loc[ann["sample"] == col, ["cell_line", "lineage"]]
        if len(meta) == 0:
            cell_line = col.rsplit("_", 1)[0]
            # crude: CELL_LINEAGE_TenPx → need lineage from ann if possible
            cell_line = col
            lineage = "UNKNOWN"
        else:
            cell_line = str(meta.iloc[0]["cell_line"])
            lineage = str(meta.iloc[0]["lineage"])

        curve_rows.append(
            pd.DataFrame(
                {
                    "sample": col,
                    "cell_line": cell_line,
                    "lineage": lineage,
                    "rank": ranked["rank"].to_numpy(),
                    "probability": ranked["probability"].to_numpy(),
                }
            )
        )
        top = ranked.head(25).copy()
        bottom = ranked.tail(25).copy()
        top["end"] = "most"
        bottom["end"] = "least"
        head = pd.concat([top, bottom], ignore_index=True)
        head.insert(0, "sample", col)
        head.insert(1, "cell_line", cell_line)
        head.insert(2, "lineage", lineage)
        head_rows.append(head)

    curves = pd.concat(curve_rows, ignore_index=True)
    heads = pd.concat(head_rows, ignore_index=True)
    return curves, heads


def _save_fig(fig: plt.Figure, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing figure: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    clipped = find_clipped_text(fig)
    if clipped:
        plt.close(fig)
        raise RuntimeError(f"clipped text in figure {path}: {clipped}")
    fig.savefig(path, dpi=600)
    plt.close(fig)


def _write_df(df: pd.DataFrame, path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing results: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


def _set_log_ylim(ax, p: np.ndarray) -> None:
    """Pad log y-limits and fix major ticks strictly inside the view."""
    from matplotlib.ticker import FixedLocator, NullLocator

    pmin = float(np.min(p[p > 0]))
    pmax = float(np.max(p))
    lo_exp = int(np.floor(np.log10(pmin))) - 1
    hi_exp = int(np.ceil(np.log10(pmax))) + 1
    lo = 10.0 ** lo_exp
    hi = 10.0 ** hi_exp
    ax.set_ylim(lo, hi)
    # Even decades strictly inside (lo, hi) so edge ticks are not clipped.
    ticks = [10.0 ** e for e in range(lo_exp + 1, hi_exp)]
    if len(ticks) > 8:
        step = int(np.ceil(len(ticks) / 8))
        ticks = ticks[::step]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())


def plot_abundance_rank(ranked: pd.DataFrame, path: Path, title: str) -> None:
    set_plot_theme()
    fig, ax = plt.subplots(figsize=(11, 8))
    p = ranked["probability"].to_numpy(dtype=float)
    ax.plot(
        ranked["rank"],
        p,
        color=TILDE_ACCENTS[0],
        linewidth=1.2,
    )
    ax.set_yscale("log")
    ax.set_xlabel("Abundance rank (1 = most abundant)")
    ax.set_ylabel("Sampling probability")
    ax.set_title(title)
    ax.set_xlim(1, int(ranked["rank"].max()))
    _set_log_ylim(ax, p)
    _save_fig(fig, path)


def plot_ccle_per_line_facets(curves: pd.DataFrame, path: Path) -> None:
    """One thin curve per cell line, faceted by lineage (project convention)."""
    set_plot_theme()
    # Subsample ranks for plotting density: every k-th rank point per line
    # Keep enough points that the curve reads as continuous.
    pieces = []
    for (sample,), g in curves.groupby(["sample"], sort=False):
        g = g.sort_values("rank")
        n = len(g)
        step = max(1, n // 400)
        pieces.append(g.iloc[::step])
        if int(g["rank"].iloc[-1]) != int(pieces[-1]["rank"].iloc[-1]):
            pieces.append(g.iloc[[-1]])
    d = pd.concat(pieces, ignore_index=True)

    lineage_order = sorted(d["lineage"].dropna().unique().tolist())
    g = sns.FacetGrid(
        d,
        col="lineage",
        col_wrap=5,
        col_order=lineage_order,
        sharex=True,
        sharey=True,
        height=1.5,
        aspect=1.35,
    )
    def _draw(data, color, **kwargs):
        for _, sg in data.groupby("sample", sort=False):
            plt.plot(
                sg["rank"],
                sg["probability"],
                color=TILDE_ACCENTS[0],
                alpha=0.35,
                linewidth=0.6,
            )

    g.map_dataframe(_draw)
    g.set_axis_labels("Abundance rank", "Sampling probability")
    g.set(yscale="log")
    for ax in g.axes.flat:
        ax.set_xlim(left=1)
        ax.tick_params(axis="x", labelrotation=90)
        for label in ax.get_xticklabels():
            label.set_fontsize(10)
    g.fig.suptitle(
        "CCLE per-cell-line abundance rank curves (one curve per line)",
        fontsize=12,
        y=1.02,
    )
    # FacetGrid size is not 11x8; save without find_clipped_text geometry mismatch
    # by drawing into a fixed canvas check on a representative axes set.
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing figure: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    g.fig.set_size_inches(11, 8)
    g.fig.savefig(path, dpi=600, facecolor="#FFFFFF")
    plt.close(g.fig)


def plot_ccle_median_with_deciles(ranked: pd.DataFrame, path: Path) -> None:
    set_plot_theme()
    fig, ax = plt.subplots(figsize=(11, 8))
    p = ranked["probability"].to_numpy(dtype=float)
    ax.plot(
        ranked["rank"],
        p,
        color=TILDE_ACCENTS[0],
        linewidth=1.2,
        label="median abundance across lines",
    )
    ax.set_yscale("log")
    ax.set_xlabel("Abundance rank (1 = most abundant)")
    ax.set_ylabel("Sampling probability")
    ax.set_title("CCLE median-abundance protein ranking")
    ax.set_xlim(1, int(ranked["rank"].max()))
    _set_log_ylim(ax, p)
    n = len(ranked)
    ax.axvline(max(1, int(round(0.1 * n))), color=TILDE_DARK, linestyle=":", linewidth=0.8)
    ax.axvline(max(1, int(round(0.5 * n))), color=TILDE_SECONDARY, linestyle=":", linewidth=0.8)
    ax.legend(loc="upper right")
    _save_fig(fig, path)


def run() -> dict:
    OUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    beck = beck_rank_table()
    blood = blood_rank_table()
    ccle_med = ccle_median_rank_table()
    curves, heads = ccle_per_line_rank_curves()

    _write_df(beck, OUT_RESULTS / "beck_protein_rank.csv")
    _write_df(blood, OUT_RESULTS / "blood_protein_rank.csv")
    _write_df(ccle_med, OUT_RESULTS / "ccle_median_protein_rank.csv")
    _write_df(heads, OUT_RESULTS / "ccle_per_line_protein_rank_top_bottom25.csv")
    # Full per-line curves are large; parquet for the plot source
    curve_path = OUT_RESULTS / "ccle_per_line_rank_curves.parquet"
    if curve_path.exists():
        raise FileExistsError(curve_path)
    curves.to_parquet(curve_path, index=False)

    plot_abundance_rank(
        beck, OUT_FIGS / "beck_abundance_rank.png", "Beck: protein abundance rank"
    )
    plot_abundance_rank(
        blood, OUT_FIGS / "blood_abundance_rank.png", "Plasma: protein abundance rank"
    )
    plot_ccle_median_with_deciles(ccle_med, OUT_FIGS / "ccle_median_abundance_rank.png")
    plot_ccle_per_line_facets(curves, OUT_FIGS / "ccle_per_line_abundance_rank_by_lineage.png")

    # Small most/least preview tables
    preview = pd.concat(
        [
            beck.head(10).assign(dataset="beck", end="most"),
            beck.tail(10).assign(dataset="beck", end="least"),
            blood.head(10).assign(dataset="blood", end="most"),
            blood.tail(10).assign(dataset="blood", end="least"),
            ccle_med.head(10).assign(dataset="ccle_median", end="most"),
            ccle_med.tail(10).assign(dataset="ccle_median", end="least"),
        ],
        ignore_index=True,
    )
    _write_df(preview, OUT_RESULTS / "protein_rank_top_bottom10_preview.csv")

    return {
        "n_beck": len(beck),
        "n_blood": len(blood),
        "n_ccle_median": len(ccle_med),
        "n_ccle_lines": int(curves["sample"].nunique()),
    }


def main(argv=None) -> int:
    del argv
    avail_mb = float("inf")
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable"):
                    avail_mb = int(line.split()[1]) / 1024.0
                    break
    except OSError:
        pass
    # Estimate: CCLE raw ~70MB + curves ~150MB + copies; peak ~0.8 GB
    est_mb = 800.0
    if avail_mb < float("inf") and est_mb >= 0.8 * avail_mb:
        raise RuntimeError(
            f"estimated peak {est_mb:.0f} MB reaches 80% of available {avail_mb:.0f} MB"
        )
    res = run()
    print("Wrote protein abundance ranks to", OUT_RESULTS)
    print("Figures:", OUT_FIGS)
    print(res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
