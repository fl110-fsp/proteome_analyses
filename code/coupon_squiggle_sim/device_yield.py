"""Outer hybrid-device yield model for coupon-collector bounds.

nanosim emits successful events only. This module maps chip scale and failure
parameters to an expected successful-event budget:

    N_success = I_ok * n_pores * (1 - d) * (1 - c) * E

where I_ok is 1 with probability (1 - f) and 0 otherwise.
Intervals were set by the user (2026-11-30): clog c in [0.01, 0.10],
events per pore E in [20, 100], failed-experiment rate f in [0.01, 0.05],
dead-pore fraction d in [0.05, 0.30].
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

PORE_COUNTS = (100, 1_000, 10_000, 100_000, 1_000_000)

# User-set intervals
CLOG_RANGE = (0.01, 0.10)
EVENTS_PER_PORE_RANGE = (20, 100)
FAIL_EXP_RANGE = (0.01, 0.05)
DEAD_PORE_RANGE = (0.05, 0.30)

COVERAGE_TARGETS = (0.50, 0.90, 0.99)


@dataclass(frozen=True)
class DeviceParams:
    """One point in the outer failure / yield model."""

    clog_rate: float
    events_per_pore: float
    fail_exp_rate: float
    dead_pore_frac: float

    def __post_init__(self) -> None:
        for name, val, lo, hi in (
            ("clog_rate", self.clog_rate, 0.0, 1.0),
            ("fail_exp_rate", self.fail_exp_rate, 0.0, 1.0),
            ("dead_pore_frac", self.dead_pore_frac, 0.0, 1.0),
        ):
            if not np.isfinite(val) or val < lo or val > hi:
                raise ValueError(f"{name} must be in [{lo}, {hi}], got {val}")
        if (
            not np.isfinite(self.events_per_pore)
            or self.events_per_pore < 0
        ):
            raise ValueError(
                f"events_per_pore must be finite and non-negative, got {self.events_per_pore}"
            )


def expected_success_events(n_pores: int, params: DeviceParams) -> float:
    """Analytic E[N_success] under the locked outer model."""
    if n_pores < 0:
        raise ValueError(f"n_pores must be non-negative, got {n_pores}")
    return (
        (1.0 - params.fail_exp_rate)
        * float(n_pores)
        * (1.0 - params.dead_pore_frac)
        * (1.0 - params.clog_rate)
        * float(params.events_per_pore)
    )


def sample_success_events(
    n_pores: int,
    params: DeviceParams,
    *,
    n_replicates: int = 1000,
    seed: int = 0,
) -> np.ndarray:
    """Monte Carlo draws of N_success (simple Bernoulli / fixed-E sampling)."""
    if n_pores < 0:
        raise ValueError(f"n_pores must be non-negative, got {n_pores}")
    if n_replicates < 1:
        raise ValueError("n_replicates must be >= 1")
    rng = np.random.default_rng(seed)
    ok = rng.random(n_replicates) >= params.fail_exp_rate
    # Per replicate: binomial counts of dead and clogged among pores
    n_dead = rng.binomial(n_pores, params.dead_pore_frac, size=n_replicates)
    n_live = n_pores - n_dead
    n_clogged = rng.binomial(n_live, params.clog_rate)
    n_productive = n_live - n_clogged
    events = ok.astype(float) * n_productive.astype(float) * float(params.events_per_pore)
    return events


def scenario_params() -> dict[str, DeviceParams]:
    """Optimistic / midpoint / pessimistic corners of the user intervals."""
    c_lo, c_hi = CLOG_RANGE
    e_lo, e_hi = EVENTS_PER_PORE_RANGE
    f_lo, f_hi = FAIL_EXP_RANGE
    d_lo, d_hi = DEAD_PORE_RANGE
    return {
        "optimistic": DeviceParams(
            clog_rate=c_lo,
            events_per_pore=float(e_hi),
            fail_exp_rate=f_lo,
            dead_pore_frac=d_lo,
        ),
        "midpoint": DeviceParams(
            clog_rate=0.5 * (c_lo + c_hi),
            events_per_pore=0.5 * (e_lo + e_hi),
            fail_exp_rate=0.5 * (f_lo + f_hi),
            dead_pore_frac=0.5 * (d_lo + d_hi),
        ),
        "pessimistic": DeviceParams(
            clog_rate=c_hi,
            events_per_pore=float(e_lo),
            fail_exp_rate=f_hi,
            dead_pore_frac=d_hi,
        ),
    }


def capacity_table(
    pore_counts: Sequence[int] = PORE_COUNTS,
    scenarios: dict[str, DeviceParams] | None = None,
) -> pd.DataFrame:
    """Expected N_success for each pore count × scenario."""
    if scenarios is None:
        scenarios = scenario_params()
    rows = []
    for name, params in scenarios.items():
        for n_pores in pore_counts:
            n_exp = expected_success_events(int(n_pores), params)
            rows.append(
                {
                    "scenario": name,
                    "n_pores": int(n_pores),
                    "expected_success_events": n_exp,
                    **{f"param_{k}": v for k, v in asdict(params).items()},
                }
            )
    return pd.DataFrame(rows)


def monte_carlo_midpoint_summary(
    pore_counts: Sequence[int] = PORE_COUNTS,
    *,
    n_replicates: int = 1000,
    seed: int = 20251111,
) -> pd.DataFrame:
    """MC summary of N_success under midpoint params at each pore count."""
    mid = scenario_params()["midpoint"]
    rows = []
    for i, n_pores in enumerate(pore_counts):
        draws = sample_success_events(
            int(n_pores), mid, n_replicates=n_replicates, seed=seed + i
        )
        rows.append(
            {
                "scenario": "midpoint",
                "n_pores": int(n_pores),
                "n_replicates": int(n_replicates),
                "mean": float(draws.mean()),
                "std": float(draws.std(ddof=1)) if n_replicates > 1 else 0.0,
                "q05": float(np.quantile(draws, 0.05)),
                "q50": float(np.quantile(draws, 0.50)),
                "q95": float(np.quantile(draws, 0.95)),
                "analytic_expected": expected_success_events(int(n_pores), mid),
            }
        )
    return pd.DataFrame(rows)


def pores_for_event_budget(
    n_events_needed: float,
    params: DeviceParams,
) -> float:
    """Pores required so E[N_success] >= n_events_needed (may exceed 1M)."""
    if n_events_needed < 0 or not np.isfinite(n_events_needed):
        raise ValueError(f"n_events_needed must be finite and >= 0, got {n_events_needed}")
    per_pore = (
        (1.0 - params.fail_exp_rate)
        * (1.0 - params.dead_pore_frac)
        * (1.0 - params.clog_rate)
        * float(params.events_per_pore)
    )
    if per_pore <= 0:
        return float("inf")
    return float(n_events_needed) / per_pore


def min_reads_for_coverage(
    probabilities: Sequence[float],
    target: float,
    *,
    n_max: int = 10**12,
) -> int | None:
    """Smallest N with exact expected coverage >= target, or None if unreachable by n_max."""
    from .coupon_stats import exact_coverage

    if not (0.0 < target <= 1.0):
        raise ValueError(f"target must be in (0, 1], got {target}")
    p = np.asarray(probabilities, dtype=float)
    lo, hi = 0, 1
    if exact_coverage(p, hi)["coverage_fraction"] < target:
        while hi < n_max and exact_coverage(p, hi)["coverage_fraction"] < target:
            hi = min(hi * 2, n_max)
        if exact_coverage(p, hi)["coverage_fraction"] < target:
            return None
    # binary search smallest N in [lo, hi]
    left, right = 0, hi
    best = hi
    while left <= right:
        mid = (left + right) // 2
        cov = exact_coverage(p, mid)["coverage_fraction"]
        if cov >= target:
            best = mid
            right = mid - 1
        else:
            left = mid + 1
    return int(best)


def coverage_targets_table(
    probabilities: Sequence[float],
    dataset: str,
    params: DeviceParams,
    targets: Iterable[float] = COVERAGE_TARGETS,
    pore_cap: int = 1_000_000,
) -> pd.DataFrame:
    """Reads and midpoint pores needed for coverage targets."""
    rows = []
    for t in targets:
        n_reads = min_reads_for_coverage(probabilities, float(t))
        if n_reads is None:
            pores = float("inf")
            within_cap = False
        else:
            pores = pores_for_event_budget(float(n_reads), params)
            within_cap = pores <= pore_cap
        rows.append(
            {
                "dataset": dataset,
                "coverage_target": float(t),
                "n_reads_needed": n_reads if n_reads is not None else np.nan,
                "pores_needed_midpoint": pores if np.isfinite(pores) else np.nan,
                "within_1M_pores": bool(within_cap),
                "reachable_by_1e12_reads": n_reads is not None,
            }
        )
    return pd.DataFrame(rows)
