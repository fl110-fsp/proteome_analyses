"""Coupon-collector and exact coverage statistics (Python port of project methods)."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd


def harmonic_coupon_collector(probabilities: Sequence[float]) -> dict:
    """Classical harmonic approximation: E[T] = sum_i 1/p_i."""
    p = np.asarray(probabilities, dtype=float)
    if p.ndim != 1 or p.size == 0:
        raise ValueError("probabilities must be a non-empty 1-d array")
    if np.any(~np.isfinite(p)) or np.any(p <= 0):
        raise ValueError("probabilities must be finite and positive")
    s = p.sum()
    if not np.isclose(s, 1.0, atol=1e-6):
        p = p / s
    expected = float(np.sum(1.0 / p))
    return {
        "n_proteins": int(p.size),
        "expected_reads": expected,
        "abundance_ratio": float(p.max() / p.min()),
        "rarest_protein_expected_reads": float(1.0 / p.min()),
        "method": "harmonic",
    }


def exact_coverage(probabilities: Sequence[float], n_reads: int) -> dict:
    """Exact coverage: P(seen_i) = 1 - (1-p_i)^N."""
    p = np.asarray(probabilities, dtype=float)
    if np.any(~np.isfinite(p)) or np.any(p <= 0):
        raise ValueError("probabilities must be finite and positive")
    s = p.sum()
    if not np.isclose(s, 1.0, atol=1e-6):
        p = p / s
    n_reads = int(n_reads)
    if n_reads < 0:
        raise ValueError("n_reads must be non-negative")
    # Use log1p for stability when N is huge and p small
    # (1-p)^N = exp(N * log1p(-p))
    log_not = n_reads * np.log1p(-p)
    # Clamp underflow
    p_not = np.exp(np.clip(log_not, -700, 0))
    det = 1.0 - p_not
    expected_seen = float(det.sum())
    return {
        "n_reads": n_reads,
        "n_proteins": int(p.size),
        "expected_proteins_seen": expected_seen,
        "coverage_fraction": expected_seen / float(p.size),
        "detection_probabilities": det,
    }


def coverage_grid(probabilities: Sequence[float], read_grid: Iterable[int]) -> pd.DataFrame:
    rows = []
    for n in read_grid:
        c = exact_coverage(probabilities, n)
        rows.append(
            {
                "n_reads": c["n_reads"],
                "expected_proteins_seen": c["expected_proteins_seen"],
                "coverage_fraction": c["coverage_fraction"],
                "n_proteins": c["n_proteins"],
                "layer": "statistical",
            }
        )
    return pd.DataFrame(rows)
