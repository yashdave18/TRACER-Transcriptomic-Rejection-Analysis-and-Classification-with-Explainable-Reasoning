"""Read-only audit and no-overwrite historical snapshot."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np

from src.data import environment, fresh_directory, load_cohort, load_predictions, sha256, write_json
from src.uncertainty.metrics import classification


def audit(root, output):
    root = Path(root)
    output = fresh_directory(output)
    files = [root / "README.md", root / "plan (1).md", root / "Flag_Ambiguity.ipynb"]
    for folder, pattern in [("data", "*.csv"), ("models", "*.ipynb"), ("preprocessing", "*.r"),
                            ("preprocessing", "*.R"), ("results", "*"), ("shap", "*")]:
        candidates = (root / folder).rglob(pattern) if folder == "preprocessing" else (root / folder).glob(pattern)
        files.extend(p for p in candidates if p.is_file())
    manifest = []
    for path in sorted(set(files)):
        if path.exists() and output.resolve() not in path.resolve().parents:
            relative = path.relative_to(root)
            dest = output / "artifacts" / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)
            manifest.append({"path": relative.as_posix(), "bytes": path.stat().st_size, "sha256": sha256(path)})
    cohorts = {}
    frames = {}
    for accession in ("GSE98320", "GSE129166"):
        frame, X, _, groups = load_cohort(root / "data" / f"{accession}.csv")
        frames[accession] = frame
        cohorts[accession] = {"samples": len(frame), "features": X.shape[1],
                              "class_counts": {k: int(v) for k, v in frame.diagnosis.value_counts().items()},
                              "missing_expression_values": int(X.isna().sum().sum()),
                              "duplicate_expression_rows": int(X.duplicated().sum()),
                              "patient_ids_available": groups is not None,
                              "sha256": sha256(root / "data" / f"{accession}.csv")}
    overlap = sorted(set(frames["GSE98320"].sample_id) & set(frames["GSE129166"].sample_id))
    pframe, y, p = load_predictions(root / "data" / "tabpfn_uncertainty_results.csv")
    development_labels = frames["GSE98320"].set_index("sample_id").diagnosis
    if set(pframe.sample_id) != set(development_labels.index) or not np.array_equal(
            development_labels.loc[pframe.sample_id].to_numpy(), pframe.y_true.to_numpy()):
        raise ValueError("Historical predictions do not align with development sample IDs/labels")
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, check=True).stdout.strip()
    write_json(output / "manifest.json", {"source_commit": commit, "environment": environment(), "files": manifest})
    metrics = classification(y, p.argmax(1))
    write_json(output / "audit.json", {"cohorts": cohorts, "overlapping_sample_ids": overlap,
               "patient_overlap": "unknown; sample IDs cannot establish patient independence",
               "historical_tabpfn": metrics, "historical_margin_below_0_15": int((np.sort(p, axis=1)[:, -1] - np.sort(p, axis=1)[:, -2] < 0.15).sum()),
               "prediction_copy_identical": sha256(root / "data/tabpfn_uncertainty_results.csv") == sha256(root / "results/tabpfn_uncertainty_results.csv"),
               "raw_source_verification": "not performed; local processed files only"})
    return cohorts
