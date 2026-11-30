"""Drive nanosim event generation for a panel FASTA."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def run_nanosim(
    fasta_path: str | Path,
    out_dir: str | Path,
    *,
    sim_version: str = "v10.4",
    n_runs: int = 2,
    n_per_run: int = 10,
    workers: int = 8,
    proteins_per_shard: int = 50,
    seed: int = 20251111,
    overwrite: bool = False,
) -> Path:
    """Call nanosim CLI; return output directory containing parquet shards."""
    fasta_path = Path(fasta_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "nanosim",
        "generate",
        "--seqs",
        str(fasta_path),
        "--out",
        str(out_dir),
        "--sim-version",
        sim_version,
        "--n-runs",
        str(n_runs),
        "--n-per-run",
        str(n_per_run),
        "--workers",
        str(workers),
        "--proteins-per-shard",
        str(proteins_per_shard),
        "--seed",
        str(seed),
    ]
    if overwrite:
        cmd.append("--overwrite")

    print("Running:", " ".join(cmd), flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"nanosim generate failed ({proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    if proc.stdout:
        print(proc.stdout)
    if proc.stderr:
        print(proc.stderr, file=sys.stderr)
    manifest = out_dir / "manifest.json"
    if not manifest.exists():
        raise RuntimeError(f"nanosim finished but no manifest at {manifest}")
    meta = json.loads(manifest.read_text())
    print(f"nanosim wrote {meta.get('n_events')} events to {out_dir}", flush=True)
    return out_dir
