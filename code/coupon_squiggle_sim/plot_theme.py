"""Shared seaborn/matplotlib theme (Tilde palette)."""

from __future__ import annotations

import seaborn as sns

TILDE_DARK = "#474665"
TILDE_SECONDARY = "#767999"
TILDE_WHITE = "#FFFFFF"
TILDE_LT2 = "#F8FFFF"
TILDE_ACCENTS = ["#5537EB", "#68E775", "#9955C3", "#8093FF", "#7CB5EF", "#C2E0E1"]


def set_plot_theme() -> None:
    sns.set_theme(
        style="ticks",
        palette=TILDE_ACCENTS,
        rc={
            "xtick.direction": "in",
            "ytick.direction": "in",
            "text.color": TILDE_DARK,
            "axes.labelcolor": TILDE_DARK,
            "axes.edgecolor": TILDE_DARK,
            "xtick.color": TILDE_DARK,
            "ytick.color": TILDE_DARK,
            "figure.figsize": (11, 8),
            "figure.constrained_layout.use": True,
            "figure.facecolor": TILDE_WHITE,
            "axes.facecolor": TILDE_WHITE,
            "savefig.facecolor": TILDE_WHITE,
            "font.size": 12,
            "axes.titlesize": 12,
            "axes.labelsize": 12,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 12,
            "legend.title_fontsize": 12,
            "savefig.format": "png",
            "savefig.dpi": 600,
        },
    )


def find_clipped_text(fig, tol_px: float = 0.5) -> list[str]:
    """Return the text of every drawn label, title or legend entry that
    extends past the figure edge. Call before fig.savefig()."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_box = fig.bbox
    clipped = []
    for ax in fig.axes:
        texts = [ax.title, ax.xaxis.label, ax.yaxis.label]
        for axis, lims in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = min(lims), max(lims)
            span = hi - lo
            for tick in axis.get_major_ticks():
                if lo - 1e-9 * span <= tick.get_loc() <= hi + 1e-9 * span:
                    texts.append(tick.label1)
            legend = ax.get_legend()
            if legend is not None:
                texts += legend.get_texts()
        for text in texts:
            if not text.get_text():
                continue
            box = text.get_window_extent(renderer)
            if (
                box.x0 < fig_box.x0 - tol_px
                or box.y0 < fig_box.y0 - tol_px
                or box.x1 > fig_box.x1 + tol_px
                or box.y1 > fig_box.y1 + tol_px
            ):
                clipped.append(text.get_text())
    return clipped
