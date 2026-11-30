"""Compare statistical coverage to ID-aware coverage."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from .coupon_stats import exact_coverage, harmonic_coupon_collector


def id_aware_coverage(
    probabilities: Sequence[float],
    recalls: Sequence[float],
    n_reads: int,
) -> dict:
    """P(protein i correctly identified at least once) = 1 - (1 - p_i * r_i)^N."""
    p = np.asarray(probabilities, dtype=float)
    r = np.asarray(recalls, dtype=float)
    if p.shape != r.shape:
        raise ValueError("probabilities and recalls must have the same shape")
    if np.any(~np.isfinite(p)) or np.any(p <= 0):
        raise ValueError("probabilities must be finite and positive")
    if np.any(~np.isfinite(r)) or np.any(r < 0) or np.any(r > 1):
        raise ValueError("recalls must be in [0, 1]")
    s = p.sum()
    if not np.isclose(s, 1.0, atol=1e-6):
        p = p / s

    eff = np.clip(p * r, 0.0, 1.0 - 1e-15)
    log_not = int(n_reads) * np.log1p(-eff)
    p_not = np.exp(np.clip(log_not, -700, 0))
    det = 1.0 - p_not
    expected = float(det.sum())
    return {
        "n_reads": int(n_reads),
        "n_proteins": int(p.size),
        "expected_proteins_seen": expected,
        "coverage_fraction": expected / float(p.size),
        "layer": "id_aware",
    }


def build_comparison(
    mapped: pd.DataFrame,
    recall_df: pd.DataFrame,
    read_grid: Iterable[int],
    mean_recall_fallback: float,
) -> dict:
    """Return coupon summary and coverage table for statistical vs ID-aware layers."""
    probs = mapped["probability"].to_numpy(dtype=float)
    coupon = harmonic_coupon_collector(probs)

    # nanosim protein_name is the FASTA id, which equals mapped protein_id
    name_col = "protein_name" if "protein_name" in recall_df.columns else "protein_id"
    recall_map = dict(zip(recall_df[name_col], recall_df["recall"]))
    recalls = np.array(
        [float(recall_map.get(pid, mean_recall_fallback)) for pid in mapped["protein_id"]],
        dtype=float,
    )

    rows = []
    for n in read_grid:
        stat = exact_coverage(probs, n)
        rows.append(
            {
                "n_reads": n,
                "expected_proteins_seen": stat["expected_proteins_seen"],
                "coverage_fraction": stat["coverage_fraction"],
                "n_proteins": stat["n_proteins"],
                "layer": "statistical",
            }
        )
        idc = id_aware_coverage(probs, recalls, n)
        rows.append(
            {
                "n_reads": n,
                "expected_proteins_seen": idc["expected_proteins_seen"],
                "coverage_fraction": idc["coverage_fraction"],
                "n_proteins": idc["n_proteins"],
                "layer": "id_aware",
            }
        )

    coverage = pd.DataFrame(rows)
    mapped_out = mapped[["protein_id", "abundance", "probability", "seq_length", "accession", "db"]].copy()
    mapped_out["recall"] = recalls
    return {"coupon": coupon, "coverage": coverage, "mapped_with_recall": mapped_out}
