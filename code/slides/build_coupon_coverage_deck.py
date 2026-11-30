"""Build a 4-slide deck: nanopore reads vs proteome coverage.

Reads numbers only from coupon_collector_compare result tables.
Uses a copy of the Tilde template; never modifies the template file.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from pptx import Presentation
from pptx.enum.shapes import PP_PLACEHOLDER
from pptx.util import Emu

from code.coupon_squiggle_sim.plot_theme import TILDE_ACCENTS, TILDE_DARK, TILDE_WHITE, set_plot_theme

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_TEMPLATE = Path.home() / "ppt_template" / "ppt_template.pptx"
DEFAULT_SUMMARY = REPO_ROOT / "results" / "coupon_collector_compare" / "coupon_summary_three_datasets.csv"
DEFAULT_COVERAGE_LONG = REPO_ROOT / "results" / "coupon_collector_compare" / "coverage_long_three_datasets.csv"
DEFAULT_OUT_PPTX = REPO_ROOT / "docs" / "2026-11-13_nanopore_reads_for_proteome_coverage.pptx"
DEFAULT_FIG_DIR = REPO_ROOT / "docs" / "deck_coupon_coverage_figures"

DATASET_LABELS = {
    "beck": "Beck (cell line)",
    "blood": "Plasma",
    "ccle_median_line": "CCLE (median line)",
}
DATASET_ORDER = ["ccle_median_line", "beck", "blood"]
DATASET_COLORS = {
    "ccle_median_line": TILDE_ACCENTS[0],
    "beck": TILDE_ACCENTS[1],
    "blood": TILDE_ACCENTS[2],
}

# Placeholder sizes from template layouts (EMU / 914400), rounded to match slide rules.
HALF_FIG = (5.8, 5.0)


def _require_new_path(path: Path) -> Path:
    if path.exists():
        raise FileExistsError(f"refusing to overwrite existing path: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def load_summaries(summary_csv: Path, coverage_long_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    if not summary_csv.is_file():
        raise FileNotFoundError(summary_csv)
    if not coverage_long_csv.is_file():
        raise FileNotFoundError(coverage_long_csv)
    summary = pd.read_csv(summary_csv)
    coverage = pd.read_csv(coverage_long_csv)
    required_summary = {"dataset", "n_proteins", "expected_reads", "cov_100000", "cov_1000000", "cov_10000000", "cov_1000000000"}
    missing = required_summary - set(summary.columns)
    if missing:
        raise ValueError(f"summary CSV missing columns: {sorted(missing)}")
    required_cov = {"dataset", "n_reads", "coverage_fraction"}
    missing_cov = required_cov - set(coverage.columns)
    if missing_cov:
        raise ValueError(f"coverage long CSV missing columns: {sorted(missing_cov)}")
    if summary["dataset"].duplicated().any():
        raise ValueError("duplicate dataset rows in summary CSV")
    return summary, coverage


def coverage_at(summary: pd.DataFrame, dataset: str, n_reads: int) -> float:
    col = f"cov_{n_reads}"
    if col not in summary.columns:
        raise KeyError(f"no column {col} in summary")
    rows = summary.loc[summary["dataset"] == dataset, col]
    if len(rows) != 1:
        raise ValueError(f"expected one row for dataset={dataset!r}, got {len(rows)}")
    return float(rows.iloc[0])


def expected_reads(summary: pd.DataFrame, dataset: str) -> float:
    rows = summary.loc[summary["dataset"] == dataset, "expected_reads"]
    if len(rows) != 1:
        raise ValueError(f"expected one row for dataset={dataset!r}, got {len(rows)}")
    return float(rows.iloc[0])


def n_proteins(summary: pd.DataFrame, dataset: str) -> int:
    rows = summary.loc[summary["dataset"] == dataset, "n_proteins"]
    if len(rows) != 1:
        raise ValueError(f"expected one row for dataset={dataset!r}, got {len(rows)}")
    return int(round(float(rows.iloc[0])))


def fmt_pct(fraction: float, digits: int = 0) -> str:
    return f"{100.0 * fraction:.{digits}f}%"


def fmt_reads(n: float) -> str:
    if n <= 0:
        raise ValueError(f"expected positive read count, got {n}")
    exp = int(f"{n:.2e}".split("e")[1])
    mant = n / (10**exp)
    return f"{mant:.2f}e{exp}"


def plot_coverage_vs_depth(coverage: pd.DataFrame, out_path: Path, figsize: tuple[float, float] = HALF_FIG) -> Path:
    _require_new_path(out_path)
    set_plot_theme()
    plot_df = coverage[coverage["dataset"].isin(DATASET_ORDER)].copy()
    plot_df["label"] = plot_df["dataset"].map(DATASET_LABELS)
    fig, ax = plt.subplots(figsize=figsize)
    for dataset in DATASET_ORDER:
        sub = plot_df[plot_df["dataset"] == dataset].sort_values("n_reads")
        ax.plot(
            sub["n_reads"],
            sub["coverage_fraction"],
            marker="o",
            color=DATASET_COLORS[dataset],
            label=DATASET_LABELS[dataset],
            lw=2.0,
        )
    ax.set_xscale("log")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Reads")
    ax.set_ylabel("Expected coverage fraction")
    ax.set_title("Expected proteome coverage vs read depth")
    ax.legend(frameon=False)
    ax.tick_params(axis="both", direction="in")
    sns.despine(ax=ax)
    fig.savefig(out_path, dpi=600, facecolor=TILDE_WHITE, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_expected_reads_bar(summary: pd.DataFrame, out_path: Path, figsize: tuple[float, float] = HALF_FIG) -> Path:
    _require_new_path(out_path)
    set_plot_theme()
    rows = []
    for dataset in DATASET_ORDER:
        rows.append({"label": DATASET_LABELS[dataset], "expected_reads": expected_reads(summary, dataset), "dataset": dataset})
    plot_df = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=figsize)
    colors = [DATASET_COLORS[d] for d in plot_df["dataset"]]
    ax.bar(plot_df["label"], plot_df["expected_reads"], color=colors, edgecolor=TILDE_DARK)
    ax.set_yscale("log")
    ax.set_ylabel("Harmonic coupon E[T] (reads)")
    ax.set_xlabel("")
    ax.set_title("Expected reads to see every protein once")
    ax.tick_params(axis="x", labelrotation=90, direction="in")
    ax.tick_params(axis="y", direction="in")
    sns.despine(ax=ax)
    fig.savefig(out_path, dpi=600, facecolor=TILDE_WHITE, bbox_inches="tight")
    plt.close(fig)
    return out_path


def clear_all_slides(prs: Presentation) -> None:
    """Remove every slide from a presentation.

    python-pptx has no public delete-slide API. This uses the documented
    internal pattern: drop the relationship and remove the sldId entry.
    """
    sld_id_lst = prs.slides._sldIdLst  # noqa: SLF001
    while len(sld_id_lst) > 0:
        sld_id = sld_id_lst[0]
        r_id = sld_id.rId
        prs.part.drop_rel(r_id)
        del sld_id_lst[0]


def layout_by_name(prs: Presentation, name: str):
    for layout in prs.slide_layouts:
        if layout.name == name:
            return layout
    raise KeyError(f"layout not found: {name!r}")


def placeholder_by_idx(slide, idx: int):
    for shape in slide.placeholders:
        if shape.placeholder_format.idx == idx:
            return shape
    raise KeyError(f"placeholder idx={idx} not on slide")


def set_notes(slide, sections: dict[str, str]) -> None:
    required = ("What the slide says", "How to go over it", "Main takeaways", "Sources")
    missing = [k for k in required if k not in sections]
    if missing:
        raise ValueError(f"notes missing sections: {missing}")
    lines = []
    for key in required:
        lines.append(f"{key}")
        lines.append(sections[key].strip())
        lines.append("")
    notes = slide.notes_slide
    tf = notes.notes_text_frame
    tf.text = "\n".join(lines).strip()


def set_body_bullets(shape, lines: list[str]) -> None:
    tf = shape.text_frame
    tf.clear()
    if not lines:
        raise ValueError("body text cannot be empty")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = line
        p.level = 0


def placeholder_size_inches(shape) -> tuple[float, float]:
    return (Emu(shape.width).inches, Emu(shape.height).inches)


def build_figures(
    summary: pd.DataFrame,
    coverage: pd.DataFrame,
    fig_dir: Path,
    coverage_size: tuple[float, float],
    expected_size: tuple[float, float],
) -> dict[str, Path]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    coverage_path = fig_dir / "coverage_vs_depth.png"
    expected_path = fig_dir / "expected_reads_complete.png"
    return {
        "coverage": plot_coverage_vs_depth(coverage, coverage_path, figsize=coverage_size),
        "expected_reads": plot_expected_reads_bar(summary, expected_path, figsize=expected_size),
    }


def build_deck(
    template_path: Path,
    summary_csv: Path,
    coverage_long_csv: Path,
    out_pptx: Path,
    fig_dir: Path,
) -> Path:
    if not template_path.is_file():
        raise FileNotFoundError(template_path)
    _require_new_path(out_pptx)

    summary, coverage = load_summaries(summary_csv, coverage_long_csv)
    for ds in DATASET_ORDER:
        if ds not in set(summary["dataset"]):
            raise ValueError(f"summary missing dataset {ds!r}")

    # Copy template so we never write into the source file.
    shutil.copy2(template_path, out_pptx)
    prs = Presentation(str(out_pptx))
    clear_all_slides(prs)

    # Measure picture placeholder from Title Content Image, then rebuild.
    pic_layout = layout_by_name(prs, "Title Content Image")
    tmp_pic = prs.slides.add_slide(pic_layout)
    pic_ph = placeholder_by_idx(tmp_pic, 10)
    pic_size = placeholder_size_inches(pic_ph)
    clear_all_slides(prs)

    figures = build_figures(summary, coverage, fig_dir, pic_size, pic_size)

    ccle = "ccle_median_line"
    beck = "beck"
    blood = "blood"
    cov_1e6_ccle = coverage_at(summary, ccle, 1_000_000)
    cov_1e6_beck = coverage_at(summary, beck, 1_000_000)
    cov_1e6_blood = coverage_at(summary, blood, 1_000_000)
    et_ccle = expected_reads(summary, ccle)
    et_beck = expected_reads(summary, beck)
    et_blood = expected_reads(summary, blood)

    # Slide 1: title
    s1 = prs.slides.add_slide(layout_by_name(prs, "Title Slide Light"))
    s1.shapes.title.text = "How many nanopore reads buy proteome coverage?"
    for shape in s1.placeholders:
        if shape.placeholder_format.type == PP_PLACEHOLDER.SUBTITLE:
            shape.text = "Coupon-collector estimates from Beck, plasma, and CCLE abundances"
            break
    set_notes(
        s1,
        {
            "What the slide says": (
                "Title slide for a short science summary of abundance-based coverage "
                "as a function of read depth."
            ),
            "How to go over it": (
                "State the planning question: given protein abundance skew, how many "
                "reads does a nanopore run need for a target coverage fraction."
            ),
            "Main takeaways": (
                "This deck answers that under abundance-proportional sampling with "
                "replacement. Identification error is out of scope here."
            ),
            "Sources": (
                f"Methods note: docs/coupon_collector_three_datasets.md. "
                f"Summary table: {summary_csv}."
            ),
        },
    )

    # Slide 2: executive summary
    s2 = prs.slides.add_slide(layout_by_name(prs, "Callout box (purple)"))
    s2.shapes.title.text = "Coverage is set by abundance skew, not by protein count alone"
    callout = placeholder_by_idx(s2, 12)
    content = placeholder_by_idx(s2, 13)
    set_body_bullets(
        callout,
        [
            f"At 1e6 reads: CCLE {fmt_pct(cov_1e6_ccle)}, "
            f"Beck {fmt_pct(cov_1e6_beck)}, plasma {fmt_pct(cov_1e6_blood)}.",
            f"Complete-universe E[T]: CCLE {fmt_reads(et_ccle)}, "
            f"Beck {fmt_reads(et_beck)}, plasma {fmt_reads(et_blood)} reads.",
        ],
    )
    set_body_bullets(
        content,
        [
            "Question: under abundance-proportional sampling, how many reads N before a target fraction of the measured protein universe has been seen?",
            f"Universes: CCLE median n={n_proteins(summary, ccle)}, Beck n={n_proteins(summary, beck)}, plasma n={n_proteins(summary, blood)}.",
            "Plasma is far more skewed than cell lysates, so the same read budget covers less of the universe.",
            "Caveat: these curves are sampling coverage only. They do not include nanopore identification error.",
        ],
    )
    set_notes(
        s2,
        {
            "What the slide says": (
                f"At one million reads, median CCLE coverage is {fmt_pct(cov_1e6_ccle, 1)}, "
                f"Beck {fmt_pct(cov_1e6_beck, 1)}, and plasma {fmt_pct(cov_1e6_blood, 1)}. "
                f"Expected reads to collect every protein once are "
                f"{fmt_reads(et_ccle)} (CCLE), {fmt_reads(et_beck)} (Beck), "
                f"and {fmt_reads(et_blood)} (plasma)."
            ),
            "How to go over it": (
                "Start with the 1e6 comparison, then the complete-coverage E[T] numbers. "
                "Point out that plasma has fewer proteins than CCLE but much worse coverage "
                "because of abundance dynamic range."
            ),
            "Main takeaways": (
                "Device planning should choose a target coverage and a matrix. "
                "Plasma needs orders of magnitude more depth than cell lysates for the same coverage."
            ),
            "Sources": (
                f"{summary_csv}. Coverage columns cov_1000000 and expected_reads. "
                "Estimator: exact expected coverage and harmonic coupon E[T] in "
                "code/coupon_squiggle_sim/coupon_stats.py."
            ),
        },
    )

    # Slide 3: coverage vs depth
    s3 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s3.shapes.title.text = "Expected coverage rises with depth, then plateaus by sample type"
    body = placeholder_by_idx(s3, 12)
    pic = placeholder_by_idx(s3, 10)
    set_body_bullets(
        body,
        [
            f"At 1e5 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 100_000))}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 100_000))}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 100_000))}.",
            f"At 1e6 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 1_000_000))}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 1_000_000))}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 1_000_000))}.",
            f"At 1e7 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 10_000_000), 1)}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 10_000_000), 1)}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 10_000_000))}.",
            f"At 1e9 reads plasma reaches {fmt_pct(coverage_at(summary, blood, 1_000_000_000))}, still short of complete.",
            "Shared depth grid: 1e3, 1e4, 1e5, 1e6, 1e7, 1e9.",
        ],
    )
    pic.insert_picture(str(figures["coverage"]))
    set_notes(
        s3,
        {
            "What the slide says": (
                "Coverage fraction versus read depth for CCLE median line, Beck, and plasma "
                "on the shared log-spaced grid. Cell lysates rise steeply; plasma stays low longer."
            ),
            "How to go over it": (
                "Walk left to right on the figure. Anchor on 1e5, 1e6, and 1e7, then note the "
                "1e9 plasma point. Keep the claim tied to the plotted curves."
            ),
            "Main takeaways": (
                "This is the reads-for-X% slide. Pick a coverage target on the y-axis and read "
                "the depth from the curve for the relevant matrix."
            ),
            "Sources": (
                f"Figure built from {coverage_long_csv}. "
                f"Exported PNG: {figures['coverage']} at picture-placeholder size."
            ),
        },
    )

    # Slide 4: practical depth table + E[T] bars (picture placeholder, not BODY overlay)
    s4 = prs.slides.add_slide(layout_by_name(prs, "Title Content Image"))
    s4.shapes.title.text = "One million reads nearly saturates CCLE; plasma is still early"
    body4 = placeholder_by_idx(s4, 12)
    pic4 = placeholder_by_idx(s4, 10)
    set_body_bullets(
        body4,
        [
            f"1e5 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 100_000))}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 100_000))}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 100_000))}.",
            f"1e6 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 1_000_000))}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 1_000_000))}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 1_000_000))}.",
            f"1e7 reads: CCLE {fmt_pct(coverage_at(summary, ccle, 10_000_000), 1)}, "
            f"Beck {fmt_pct(coverage_at(summary, beck, 10_000_000), 1)}, "
            f"plasma {fmt_pct(coverage_at(summary, blood, 10_000_000))}.",
            f"1e9 reads: plasma {fmt_pct(coverage_at(summary, blood, 1_000_000_000))} (still incomplete).",
            "Complete collection E[T] is the wrong planning number for plasma if the goal is a high but partial coverage target.",
        ],
    )
    pic4.insert_picture(str(figures["expected_reads"]))
    set_notes(
        s4,
        {
            "What the slide says": (
                "Tabulates coverage at 1e5, 1e6, 1e7, and 1e9, and shows harmonic E[T] for "
                "complete coverage on a log scale. CCLE saturates early; plasma does not."
            ),
            "How to go over it": (
                "Read the depth table first, then the bar chart. Contrast 1e6 for CCLE versus "
                "plasma. End on the planning implication for a partial coverage target."
            ),
            "Main takeaways": (
                "One million reads nearly saturates median CCLE coverage. Plasma at the same "
                "depth is still early. Choose depth from a coverage target, not from complete E[T]."
            ),
            "Sources": (
                f"{summary_csv} for tabulated coverages and expected_reads. "
                f"Bar chart: {figures['expected_reads']}."
            ),
        },
    )

    prs.save(str(out_pptx))
    return out_pptx


def verify_deck(pptx_path: Path, expected_slides: int = 4) -> dict[str, Any]:
    prs = Presentation(str(pptx_path))
    if len(prs.slides) != expected_slides:
        raise AssertionError(f"expected {expected_slides} slides, got {len(prs.slides)}")
    report = {"n_slides": len(prs.slides), "slides": []}
    for i, slide in enumerate(prs.slides):
        empty = []
        for shape in slide.placeholders:
            if not shape.has_text_frame:
                continue
            text = shape.text_frame.text.strip()
            # Skip date/footer/slide number placeholders.
            ph_type = shape.placeholder_format.type
            if ph_type in (
                PP_PLACEHOLDER.DATE,
                PP_PLACEHOLDER.FOOTER,
                PP_PLACEHOLDER.SLIDE_NUMBER,
            ):
                continue
            if not text:
                empty.append(shape.placeholder_format.idx)
        notes_text = slide.notes_slide.notes_text_frame.text
        for label in ("What the slide says", "How to go over it", "Main takeaways", "Sources"):
            if label not in notes_text:
                raise AssertionError(f"slide {i} notes missing {label!r}")
        if empty:
            raise AssertionError(f"slide {i} has empty placeholders: {empty}")
        report["slides"].append({"index": i, "layout": slide.slide_layout.name})
    return report


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--template", type=Path, default=DEFAULT_TEMPLATE)
    p.add_argument("--summary-csv", type=Path, default=DEFAULT_SUMMARY)
    p.add_argument("--coverage-long-csv", type=Path, default=DEFAULT_COVERAGE_LONG)
    p.add_argument("--out-pptx", type=Path, default=DEFAULT_OUT_PPTX)
    p.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> Path:
    args = parse_args(argv)
    out = build_deck(
        template_path=args.template,
        summary_csv=args.summary_csv,
        coverage_long_csv=args.coverage_long_csv,
        out_pptx=args.out_pptx,
        fig_dir=args.fig_dir,
    )
    verify_deck(out)
    return out


if __name__ == "__main__":
    path = main()
    print(path)
