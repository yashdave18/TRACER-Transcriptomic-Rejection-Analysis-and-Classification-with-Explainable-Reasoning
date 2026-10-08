"""Explicit class order, validated inputs, and reproducibility metadata."""
import csv
import hashlib
import importlib.metadata
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd

CLASSES = ("ABMR", "NR", "TCMR")


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def environment():
    versions = {}
    for name in ("numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "tabpfn", "xgboost"):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    source_root = Path(__file__).resolve().parent
    return {"python": platform.python_version(), "platform": platform.platform(), "packages": versions,
            "source_sha256": {p.relative_to(source_root).as_posix(): sha256(p)
                              for p in sorted(source_root.rglob("*.py"))}}


def fresh_directory(path):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=False)
    return path


def load_cohort(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        header = next(csv.reader(handle))
    if len(header) != len(set(header)):
        raise ValueError("Duplicate column names in cohort")
    frame = pd.read_csv(path, dtype={"sample_id": str, "patient_id": str})
    required = {"sample_id", "diagnosis"}
    if not required.issubset(frame):
        raise ValueError("Cohort requires sample_id and diagnosis")
    if frame.empty or frame.sample_id.isna().any() or frame.sample_id.str.strip().eq("").any():
        raise ValueError("Cohort must have nonempty sample IDs")
    if frame.sample_id.duplicated().any():
        raise ValueError("Duplicate sample IDs")
    if frame.diagnosis.isna().any() or not set(frame.diagnosis).issubset(CLASSES):
        raise ValueError(f"Only explicit labels {CLASSES} are accepted")
    if "patient_id" in frame and (frame.patient_id.isna().any() or frame.patient_id.str.strip().eq("").any()):
        raise ValueError("Incomplete patient identifiers; resolve before splitting")
    features = frame.drop(columns=["sample_id", "diagnosis", "patient_id"], errors="ignore")
    if features.shape[1] == 0:
        raise ValueError("No expression features")
    features = features.apply(pd.to_numeric, errors="raise")
    if np.isinf(features.to_numpy()).any() or features.isna().all().any():
        raise ValueError("Infinite or completely missing expression feature")
    y = np.array([CLASSES.index(label) for label in frame.diagnosis])
    groups = frame.patient_id.to_numpy() if "patient_id" in frame else None
    return frame, features, y, groups


def load_predictions(path):
    frame = pd.read_csv(path, dtype={"sample_id": str, "patient_id": str})
    needed = {"sample_id", "y_true", *[f"P_{c}" for c in CLASSES]}
    if not needed.issubset(frame) or frame.empty:
        raise ValueError(f"Predictions require {sorted(needed)}")
    if frame.sample_id.isna().any() or frame.sample_id.duplicated().any():
        raise ValueError("Predictions must have unique nonmissing sample IDs")
    if frame.y_true.isna().any() or not set(frame.y_true).issubset(CLASSES):
        raise ValueError("Unknown true label")
    p = frame[[f"P_{c}" for c in CLASSES]].to_numpy(dtype=float)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any() or not np.allclose(p.sum(1), 1, atol=1e-6, rtol=0):
        raise ValueError("Probabilities must be finite, in [0,1], and sum to one")
    # Correct only accepted serialization roundoff; never repair invalid probabilities.
    p = p / p.sum(1, keepdims=True)
    predicted = np.array(CLASSES)[p.argmax(1)]
    if "y_pred" in frame and not np.array_equal(predicted, frame.y_pred.to_numpy()):
        raise ValueError("y_pred disagrees with argmax probabilities in explicit class order")
    if "patient_id" in frame and frame.patient_id.isna().any():
        raise ValueError("Incomplete patient identifiers")
    y = np.array([CLASSES.index(label) for label in frame.y_true])
    return frame, y, p
