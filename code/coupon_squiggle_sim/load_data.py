"""Load Beck and blood abundance tables."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def load_beck(path: str | Path) -> pd.DataFrame:
    """Beck 2011 copies-per-cell table (sheet Copies per cell)."""
    path = Path(path)
    df = pd.read_excel(path, sheet_name="Copies per cell", skiprows=1)
    if "SP_id" not in df.columns or "copies per cell" not in df.columns:
        raise ValueError(f"Beck file missing expected columns: {list(df.columns)}")

    copies = (
        df["copies per cell"]
        .astype(str)
        .str.replace(">", "", regex=False)
        .replace({"nan": np.nan, "None": np.nan})
    )
    copies = pd.to_numeric(copies, errors="coerce").fillna(500.0)
    if (copies <= 0).any():
        raise ValueError("Beck copies per cell contains non-positive values after cleaning")

    out = pd.DataFrame(
        {
            "protein_id": df["SP_id"].astype(str).str.strip(),
            "abundance": copies.astype(float),
            "source": "beck",
        }
    )
    out = out[out["protein_id"].ne("") & out["protein_id"].ne("nan")].copy()
    out["probability"] = out["abundance"] / out["abundance"].sum()
    return out.reset_index(drop=True)


def load_blood(path: str | Path) -> pd.DataFrame:
    """Blood MS concentration table (Gene, Conc [pg/L])."""
    path = Path(path)
    df = pd.read_excel(path)
    conc_col = None
    for c in df.columns:
        if "conc" in str(c).lower():
            conc_col = c
            break
    if "Gene" not in df.columns or conc_col is None:
        raise ValueError(f"Blood file missing Gene/Conc columns: {list(df.columns)}")

    conc = pd.to_numeric(df[conc_col], errors="coerce")
    out = pd.DataFrame(
        {
            "protein_id": df["Gene"].astype(str).str.strip(),
            "abundance": conc.astype(float),
            "source": "blood",
        }
    )
    out = out[out["protein_id"].ne("") & out["protein_id"].ne("nan")].copy()
    out = out[np.isfinite(out["abundance"]) & (out["abundance"] > 0)].copy()
    if out.empty:
        raise ValueError("Blood table has no positive concentrations")
    out["probability"] = out["abundance"] / out["abundance"].sum()
    return out.reset_index(drop=True)
