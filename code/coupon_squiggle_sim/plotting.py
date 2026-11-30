"""Seaborn figures for coupon vs squiggle comparison."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


sns.set_theme(style="whitegrid", context="talk")


def _save(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_abundance_rank(mapped: pd.DataFrame, path: Path, title: str) -> None:
    d = mapped.sort_values("probability", ascending=False).reset_index(drop=True)
    d["rank"] = np.arange(1, len(d) + 1)
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.scatterplot(data=d, x="rank", y="probability", s=12, ax=ax, edgecolor=None, alpha=0.5)
    ax.set_yscale("log")
    ax.set_xlabel("Abundance rank")
    ax.set_ylabel("Sampling probability")
    ax.set_title(title)
    _save(fig, path)


def plot_coverage_at_depths(coverage: pd.DataFrame, path: Path, title: str) -> None:
    d = coverage.copy()
    d["n_reads_label"] = d["n_reads"].map(lambda n: f"{n:,}")
    # preserve order
    order = sorted(d["n_reads"].unique())
    label_order = [f"{n:,}" for n in order]
    fig, ax = plt.subplots(figsize=(11, 5.5))
    sns.barplot(
        data=d,
        x="n_reads_label",
        y="coverage_fraction",
        hue="layer",
        order=label_order,
        ax=ax,
    )
    ax.set_xlabel("Reads")
    ax.set_ylabel("Proteome coverage fraction")
    ax.set_title(title)
    ax.set_ylim(0, 1.05)
    ax.tick_params(axis="x", rotation=30)
    _save(fig, path)


def plot_recall_vs_abundance(mapped_with_recall: pd.DataFrame, path: Path, title: str) -> None:
    d = mapped_with_recall.copy()
    d["abundance_rank"] = d["probability"].rank(ascending=False, method="first")
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.scatterplot(
        data=d,
        x="abundance_rank",
        y="recall",
        s=14,
        alpha=0.45,
        edgecolor=None,
        ax=ax,
    )
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("Abundance rank")
    ax.set_ylabel("Per-protein ID recall")
    ax.set_title(title)
    _save(fig, path)


def plot_confusion(conf: pd.DataFrame, path: Path, title: str) -> None:
    if conf.empty:
        return
    fig, ax = plt.subplots(figsize=(10, 8))
    sns.heatmap(conf, cmap="mako", ax=ax, cbar_kws={"label": "events"})
    ax.set_title(title)
    ax.set_xlabel("Predicted")
    ax.set_ylabel("True")
    _save(fig, path)


def plot_depth_dwell(events_summary: pd.DataFrame, path: Path, title: str) -> None:
    d = events_summary.copy()
    d["log_dwell_ms"] = np.log10(np.clip(d["dwell_ms"], 1e-3, None))
    d["abundance_rank"] = d["probability"].rank(ascending=False, method="first")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    sns.scatterplot(
        data=d,
        x="abundance_rank",
        y="amp_norm",
        s=10,
        alpha=0.35,
        edgecolor=None,
        ax=axes[0],
    )
    axes[0].set_title("Depth vs abundance rank")
    axes[0].set_xlabel("Abundance rank")
    axes[0].set_ylabel("Depth (amp_norm)")
    sns.scatterplot(
        data=d,
        x="abundance_rank",
        y="log_dwell_ms",
        s=10,
        alpha=0.35,
        edgecolor=None,
        ax=axes[1],
    )
    axes[1].set_title("log10 dwell vs abundance rank")
    axes[1].set_xlabel("Abundance rank")
    axes[1].set_ylabel("log10(dwell_ms)")
    fig.suptitle(title)
    _save(fig, path)


def plot_compare_coverage(beck_cov: pd.DataFrame, blood_cov: pd.DataFrame, path: Path) -> None:
    a = beck_cov.copy()
    a["panel"] = "beck"
    b = blood_cov.copy()
    b["panel"] = "blood"
    d = pd.concat([a, b], ignore_index=True)
    d["n_reads_label"] = d["n_reads"].map(lambda n: f"{n:,}")
    order = [f"{n:,}" for n in sorted(d["n_reads"].unique())]
    fig, ax = plt.subplots(figsize=(12, 6))
    sns.lineplot(
        data=d,
        x="n_reads_label",
        y="coverage_fraction",
        hue="panel",
        style="layer",
        markers=True,
        ax=ax,
        sort=False,
    )
    # enforce x order
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=30)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Reads")
    ax.set_ylabel("Proteome coverage fraction")
    ax.set_title("Beck vs blood: statistical and ID-aware coverage")
    _save(fig, path)
