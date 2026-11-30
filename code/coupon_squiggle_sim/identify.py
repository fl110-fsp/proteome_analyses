"""Nearest-centroid identification on downsampled nanosim waveforms."""

from __future__ import annotations

from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


def _resample_batch(cores: List[np.ndarray], length: int = 128) -> np.ndarray:
    out = np.zeros((len(cores), length), dtype=np.float64)
    dst = np.linspace(0.0, 1.0, num=length)
    for i, x in enumerate(cores):
        x = np.asarray(x, dtype=np.float64)
        if x.size == length:
            y = x
        elif x.size < 2:
            y = np.full(length, float(x[0]) if x.size else 1.0)
        else:
            src = np.linspace(0.0, 1.0, num=x.size)
            y = np.interp(dst, src, x)
        y = y - y.mean()
        n = np.linalg.norm(y)
        out[i] = y if n < 1e-12 else y / n
    return out


def _core_slices(
    waveforms: List[np.ndarray],
    baselines: np.ndarray,
    pad_s: np.ndarray,
    fs_hz: np.ndarray,
) -> List[np.ndarray]:
    cores = []
    for i, w in enumerate(waveforms):
        x = np.asarray(w, dtype=np.float64) / float(baselines[i])
        pad = int(round(float(pad_s[i]) * float(fs_hz[i])))
        edge = int(round(0.001 * float(fs_hz[i])))
        a = pad + edge
        b = x.size - pad - edge
        if b <= a + 4:
            a, b = pad, x.size - pad
        if b <= a + 2:
            cores.append(x)
        else:
            cores.append(x[a:b])
    return cores


def load_event_features(events_dir: str | Path, length: int = 128) -> pd.DataFrame:
    events_dir = Path(events_dir)
    shards = sorted(events_dir.glob("shard_*.parquet"))
    if not shards:
        raise FileNotFoundError(f"No shard_*.parquet in {events_dir}")

    frames = []
    for shard in shards:
        table = pq.read_table(
            shard,
            columns=[
                "protein_name",
                "run_id",
                "event",
                "waveform",
                "dwell_ms",
                "baseline_pa",
                "fs_hz",
                "waveform_baseline_pad_s",
                "amp_norm",
            ],
        )
        df = table.to_pandas()
        cores = _core_slices(
            df["waveform"].tolist(),
            df["baseline_pa"].to_numpy(),
            df["waveform_baseline_pad_s"].to_numpy(),
            df["fs_hz"].to_numpy(),
        )
        feats = _resample_batch(cores, length=length)
        run_raw = df["run_id"].astype(str)
        # nanosim run_id looks like "P04406#r0"
        run_idx = (
            run_raw.str.extract(r"#r(\d+)$", expand=False)
            .fillna(run_raw)
            .astype(str)
        )
        part = pd.DataFrame(
            {
                "protein_name": df["protein_name"].to_numpy(),
                "run_id": run_idx.to_numpy(),
                "event": df["event"].to_numpy(dtype=int),
                "dwell_ms": df["dwell_ms"].to_numpy(dtype=float),
                "amp_norm": df["amp_norm"].to_numpy(dtype=float),
            }
        )
        part["feature"] = list(feats)
        frames.append(part)
        print(f"  loaded {shard.name}: {len(part)} events", flush=True)

    out = pd.concat(frames, ignore_index=True)
    if out.empty:
        raise ValueError(f"No events loaded from {events_dir}")
    return out


def train_test_split_by_run(events: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    runs = sorted(events["run_id"].unique())
    if len(runs) < 2:
        train = events.iloc[::2].copy()
        test = events.iloc[1::2].copy()
        return train, test
    train = events[events["run_id"] == runs[0]].copy()
    test = events[events["run_id"] != runs[0]].copy()
    return train, test


def build_centroids(train: pd.DataFrame) -> Tuple[np.ndarray, List[str]]:
    labels = sorted(train["protein_name"].unique())
    d = int(train["feature"].iloc[0].shape[0])
    cents = np.zeros((len(labels), d), dtype=np.float64)
    for i, name in enumerate(labels):
        feats = np.stack(train.loc[train["protein_name"] == name, "feature"].to_list())
        c = feats.mean(axis=0)
        c = c - c.mean()
        n = np.linalg.norm(c)
        cents[i] = c if n < 1e-12 else c / n
    return cents, labels


def predict_chunked(
    features: np.ndarray,
    centroids: np.ndarray,
    labels: List[str],
    chunk_size: int = 2000,
) -> np.ndarray:
    preds = []
    label_arr = np.asarray(labels, dtype=object)
    for start in range(0, features.shape[0], chunk_size):
        block = features[start : start + chunk_size]
        scores = block @ centroids.T
        idx = scores.argmax(axis=1)
        preds.append(label_arr[idx])
    return np.concatenate(preds)


def evaluate_identification(events: pd.DataFrame) -> dict:
    train, test = train_test_split_by_run(events)
    centroids, labels = build_centroids(train)
    label_set = set(labels)
    test = test[test["protein_name"].isin(label_set)].copy()
    if test.empty:
        raise ValueError("No test events after train/test split")

    X = np.stack(test["feature"].to_list())
    y_true = test["protein_name"].to_numpy()
    y_pred = predict_chunked(X, centroids, labels)
    correct = y_true == y_pred
    overall_acc = float(correct.mean())

    per = (
        pd.DataFrame({"protein_name": y_true, "correct": correct.astype(float)})
        .groupby("protein_name", as_index=False)["correct"]
        .mean()
        .rename(columns={"correct": "recall"})
    )

    top = pd.Series(y_true).value_counts().head(40).index.tolist()
    mask = np.isin(y_true, top)
    conf = pd.crosstab(
        pd.Series(y_true[mask], name="true"),
        pd.Series(y_pred[mask], name="pred"),
    )

    return {
        "overall_accuracy": overall_acc,
        "n_train": int(len(train)),
        "n_test": int(len(test)),
        "n_classes": int(len(labels)),
        "per_protein_recall": per,
        "confusion_top40": conf,
        "test_predictions": pd.DataFrame(
            {
                "protein_name": y_true,
                "predicted": y_pred,
                "correct": correct,
                "amp_norm": test["amp_norm"].to_numpy(),
                "dwell_ms": test["dwell_ms"].to_numpy(),
            }
        ),
    }
