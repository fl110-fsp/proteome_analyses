"""Map abundance table IDs to UniProt FASTA sequences."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import pandas as pd

ACC_RE = re.compile(r"^>(sp|tr)\|([A-Z0-9]+)\|")
GN_RE = re.compile(r" GN=([^\s]+)")


@dataclass
class SeqHit:
    accession: str
    db: str  # sp or tr
    gene: Optional[str]
    sequence: str
    header: str

    @property
    def length(self) -> int:
        return len(self.sequence)


def iter_fasta(path: str | Path) -> Iterable[SeqHit]:
    path = Path(path)
    header = None
    chunks = []
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield _parse_hit(header, "".join(chunks))
                header = line
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            yield _parse_hit(header, "".join(chunks))


def _parse_hit(header: str, sequence: str) -> SeqHit:
    m = ACC_RE.match(header)
    if not m:
        raise ValueError(f"Unrecognized FASTA header: {header[:80]}")
    gn = GN_RE.search(header)
    return SeqHit(
        accession=m.group(2),
        db=m.group(1),
        gene=gn.group(1) if gn else None,
        sequence=sequence.upper(),
        header=header[1:],
    )


def _better(a: SeqHit, b: SeqHit) -> SeqHit:
    """Prefer SwissProt, then longer sequence."""
    if a.db != b.db:
        return a if a.db == "sp" else b
    return a if a.length >= b.length else b


def build_accession_index(fasta_path: str | Path) -> Dict[str, SeqHit]:
    index: Dict[str, SeqHit] = {}
    for hit in iter_fasta(fasta_path):
        prev = index.get(hit.accession)
        index[hit.accession] = hit if prev is None else _better(prev, hit)
    return index


def build_gene_index(fasta_path: str | Path) -> Dict[str, SeqHit]:
    index: Dict[str, SeqHit] = {}
    for hit in iter_fasta(fasta_path):
        if not hit.gene:
            continue
        prev = index.get(hit.gene)
        index[hit.gene] = hit if prev is None else _better(prev, hit)
    return index


def map_beck(panel: pd.DataFrame, fasta_path: str | Path) -> Tuple[pd.DataFrame, dict]:
    index = build_accession_index(fasta_path)
    rows = []
    unmapped = []
    for _, r in panel.iterrows():
        hit = index.get(r["protein_id"])
        if hit is None:
            unmapped.append(r["protein_id"])
            continue
        rows.append(
            {
                "protein_id": r["protein_id"],
                "abundance": r["abundance"],
                "source": r["source"],
                "accession": hit.accession,
                "db": hit.db,
                "gene": hit.gene,
                "seq_length": hit.length,
                "sequence": hit.sequence,
            }
        )
    mapped = pd.DataFrame(rows)
    if mapped.empty:
        raise ValueError("No Beck proteins mapped to FASTA")
    mapped["probability"] = mapped["abundance"] / mapped["abundance"].sum()
    report = {
        "n_input": int(len(panel)),
        "n_mapped": int(len(mapped)),
        "n_unmapped": int(len(unmapped)),
        "unmapped_ids": unmapped[:50],
    }
    return mapped.reset_index(drop=True), report


def map_blood(panel: pd.DataFrame, fasta_path: str | Path) -> Tuple[pd.DataFrame, dict]:
    index = build_gene_index(fasta_path)
    rows = []
    unmapped = []
    for _, r in panel.iterrows():
        hit = index.get(r["protein_id"])
        if hit is None:
            unmapped.append(r["protein_id"])
            continue
        rows.append(
            {
                "protein_id": r["protein_id"],
                "abundance": r["abundance"],
                "source": r["source"],
                "accession": hit.accession,
                "db": hit.db,
                "gene": hit.gene,
                "seq_length": hit.length,
                "sequence": hit.sequence,
            }
        )
    mapped = pd.DataFrame(rows)
    if mapped.empty:
        raise ValueError("No blood proteins mapped to FASTA")
    mapped["probability"] = mapped["abundance"] / mapped["abundance"].sum()
    report = {
        "n_input": int(len(panel)),
        "n_mapped": int(len(mapped)),
        "n_unmapped": int(len(unmapped)),
        "unmapped_ids": unmapped[:50],
    }
    return mapped.reset_index(drop=True), report


def write_panel_fasta(mapped: pd.DataFrame, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for _, r in mapped.iterrows():
            fh.write(f">{r['protein_id']}\n")
            seq = r["sequence"]
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    return path
