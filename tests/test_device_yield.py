"""Tests for the hybrid-device outer yield model.

Fixtures use obviously synthetic probabilities and parameters, not real
proteome abundances.
"""

from __future__ import annotations

import numpy as np
import pytest

from code.coupon_squiggle_sim.coupon_stats import exact_coverage
from code.coupon_squiggle_sim.device_yield import (
    DeviceParams,
    capacity_table,
    expected_success_events,
    min_reads_for_coverage,
    pores_for_event_budget,
    sample_success_events,
    scenario_params,
)


def test_failed_experiment_zeros_expectation():
    p = DeviceParams(
        clog_rate=0.0, events_per_pore=100.0, fail_exp_rate=1.0, dead_pore_frac=0.0
    )
    assert expected_success_events(1000, p) == 0.0


def test_all_dead_pores_zero():
    p = DeviceParams(
        clog_rate=0.0, events_per_pore=100.0, fail_exp_rate=0.0, dead_pore_frac=1.0
    )
    assert expected_success_events(500, p) == 0.0


def test_all_clogged_zero():
    p = DeviceParams(
        clog_rate=1.0, events_per_pore=100.0, fail_exp_rate=0.0, dead_pore_frac=0.0
    )
    assert expected_success_events(500, p) == 0.0


def test_analytic_expected_matches_formula():
    p = DeviceParams(
        clog_rate=0.1, events_per_pore=50.0, fail_exp_rate=0.05, dead_pore_frac=0.2
    )
    n_pores = 1000
    got = expected_success_events(n_pores, p)
    want = 0.95 * 1000 * 0.8 * 0.9 * 50.0
    assert got == pytest.approx(want)


def test_mc_mean_near_analytic_midpoint():
    p = DeviceParams(
        clog_rate=0.05, events_per_pore=60.0, fail_exp_rate=0.03, dead_pore_frac=0.1
    )
    n_pores = 10_000
    analytic = expected_success_events(n_pores, p)
    draws = sample_success_events(n_pores, p, n_replicates=2000, seed=7)
    assert draws.mean() == pytest.approx(analytic, rel=0.05)


def test_scenario_corners_ordered_capacity():
    scenarios = scenario_params()
    n = 10_000
    opt = expected_success_events(n, scenarios["optimistic"])
    mid = expected_success_events(n, scenarios["midpoint"])
    pes = expected_success_events(n, scenarios["pessimistic"])
    assert opt > mid > pes > 0


def test_capacity_table_shape():
    df = capacity_table(pore_counts=(100, 1000))
    assert set(df["scenario"]) == {"optimistic", "midpoint", "pessimistic"}
    assert len(df) == 6
    assert (df["expected_success_events"] > 0).all()


def test_pores_for_budget_inverts_expectation():
    p = scenario_params()["midpoint"]
    n_pores = 12_345
    budget = expected_success_events(n_pores, p)
    assert pores_for_event_budget(budget, p) == pytest.approx(n_pores)


def test_coverage_at_capacity_matches_exact():
    # Synthetic unequal probabilities (not a real proteome).
    p = np.array([0.5, 0.3, 0.15, 0.05], dtype=float)
    n = 20
    cov = exact_coverage(p, n)
    expected_seen = float(np.sum(1.0 - (1.0 - p) ** n))
    assert cov["expected_proteins_seen"] == pytest.approx(expected_seen)
    assert cov["coverage_fraction"] == pytest.approx(expected_seen / float(p.size))


def test_min_reads_for_coverage_synthetic():
    p = np.array([0.5, 0.5], dtype=float)
    n = min_reads_for_coverage(p, 0.75)
    assert n is not None
    assert exact_coverage(p, n)["coverage_fraction"] >= 0.75
    if n > 0:
        assert exact_coverage(p, n - 1)["coverage_fraction"] < 0.75


def test_device_params_reject_bad_rates():
    with pytest.raises(ValueError):
        DeviceParams(
            clog_rate=1.5, events_per_pore=10.0, fail_exp_rate=0.0, dead_pore_frac=0.0
        )
    with pytest.raises(ValueError):
        expected_success_events(-1, scenario_params()["midpoint"])
