"""Tests for protein abundance ranking (synthetic abundances only)."""

from __future__ import annotations

import numpy as np
import pytest

from code.coupon_squiggle_sim.protein_ranks import _rank_table


def test_rank_table_orders_most_to_least():
    # Synthetic IDs and abundances, not a real proteome.
    ids = np.array(["A", "B", "C"])
    abund = np.array([10.0, 100.0, 1.0])
    ranked = _rank_table(ids, abund)
    assert ranked["protein_id"].tolist() == ["B", "A", "C"]
    assert ranked["rank"].tolist() == [1, 2, 3]
    assert ranked["probability"].sum() == pytest.approx(1.0)
    assert ranked["probability"].iloc[0] == pytest.approx(100.0 / 111.0)


def test_rank_table_drops_nonpositive():
    ids = np.array(["A", "B", "C"])
    abund = np.array([5.0, 0.0, np.nan])
    ranked = _rank_table(ids, abund)
    assert ranked["protein_id"].tolist() == ["A"]
    assert ranked["probability"].iloc[0] == pytest.approx(1.0)


def test_rank_table_rejects_empty():
    with pytest.raises(ValueError, match="no positive"):
        _rank_table(np.array(["A"]), np.array([0.0]))
