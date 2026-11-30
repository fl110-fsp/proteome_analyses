"""Tests for nanosim CLI wiring (mocked subprocess; no real event generation)."""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from code.coupon_squiggle_sim.simulate_events import run_nanosim


def test_run_nanosim_default_is_v10_4(tmp_path: Path):
    fasta = tmp_path / "panel.fasta"
    fasta.write_text(">p1\nACDE\n")
    out = tmp_path / "events"
    manifest = {"n_events": 0}

    def fake_run(cmd, capture_output, text):
        out.mkdir(parents=True, exist_ok=True)
        (out / "manifest.json").write_text(json.dumps(manifest))
        assert "--sim-version" in cmd
        assert cmd[cmd.index("--sim-version") + 1] == "v10.4"
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("code.coupon_squiggle_sim.simulate_events.subprocess.run", side_effect=fake_run):
        got = run_nanosim(fasta, out)
    assert got == out


def test_run_nanosim_accepts_explicit_v10_4(tmp_path: Path):
    fasta = tmp_path / "panel.fasta"
    fasta.write_text(">p1\nACDE\n")
    out = tmp_path / "events"

    def fake_run(cmd, capture_output, text):
        out.mkdir(parents=True, exist_ok=True)
        (out / "manifest.json").write_text(json.dumps({"n_events": 1}))
        assert cmd[cmd.index("--sim-version") + 1] == "v10.4"
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("code.coupon_squiggle_sim.simulate_events.subprocess.run", side_effect=fake_run):
        run_nanosim(fasta, out, sim_version="v10.4")


def test_run_nanosim_can_request_v10_3(tmp_path: Path):
    fasta = tmp_path / "panel.fasta"
    fasta.write_text(">p1\nACDE\n")
    out = tmp_path / "events"

    def fake_run(cmd, capture_output, text):
        out.mkdir(parents=True, exist_ok=True)
        (out / "manifest.json").write_text(json.dumps({"n_events": 1}))
        assert cmd[cmd.index("--sim-version") + 1] == "v10.3"
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("code.coupon_squiggle_sim.simulate_events.subprocess.run", side_effect=fake_run):
        run_nanosim(fasta, out, sim_version="v10.3")


def test_run_nanosim_raises_on_nonzero(tmp_path: Path):
    fasta = tmp_path / "panel.fasta"
    fasta.write_text(">p1\nACDE\n")
    out = tmp_path / "events"
    with patch(
        "code.coupon_squiggle_sim.simulate_events.subprocess.run",
        return_value=MagicMock(returncode=2, stdout="out", stderr="err"),
    ):
        with pytest.raises(RuntimeError, match="nanosim generate failed"):
            run_nanosim(fasta, out, sim_version="v10.4")
