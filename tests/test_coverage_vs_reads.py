"""Tests for statistical vs ID-aware coverage on the shared reads/events axis.

Uses obviously synthetic probabilities and recalls, not real proteomes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from code.coupon_squiggle_sim.compare import id_aware_coverage
from code.coupon_squiggle_sim.coupon_stats import exact_coverage


def test_successful_events_equal_reads_in_coverage():
    # Synthetic two-protein panel.
    p = np.array([0.8, 0.2], dtype=float)
    r = np.array([1.0, 1.0], dtype=float)
    n_events = 50
    stat = exact_coverage(p, n_events)
    idc = id_aware_coverage(p, r, n_events)
    # With perfect recall, ID-aware matches statistical.
    assert idc["coverage_fraction"] == pytest.approx(stat["coverage_fraction"])


def test_id_thinning_reduces_coverage():
    p = np.array([0.5, 0.5], dtype=float)
    r = np.array([0.1, 0.1], dtype=float)
    n = 100
    stat = exact_coverage(p, n)["coverage_fraction"]
    idc = id_aware_coverage(p, r, n)["coverage_fraction"]
    assert idc < stat
