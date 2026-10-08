"""Definitions are fixed in reports/evaluation_protocol.md."""
import numpy as np
import pandas as pd
from sklearn.metrics import (accuracy_score, average_precision_score, classification_report,
                             confusion_matrix, f1_score, log_loss, roc_auc_score)

from src.data import CLASSES


def classification(y, pred, labels=(0, 1, 2)):
    if not len(y):
        return {"n": 0, "accuracy": None, "macro_f1": None, "balanced_accuracy": None}
    report = classification_report(y, pred, labels=list(labels),
                                   target_names=[CLASSES[i] for i in labels],
                                   output_dict=True, zero_division=0)
    present = [i for i in labels if np.any(np.asarray(y) == i)]
    return {"n": len(y), "accuracy": float(accuracy_score(y, pred)),
            "macro_f1": float(f1_score(y, pred, labels=list(labels), average="macro", zero_division=0)),
            "balanced_accuracy": float(np.mean([report[CLASSES[i]]["recall"] for i in present])),
            "per_class": {CLASSES[i]: report[CLASSES[i]] for i in labels},
            "confusion_matrix_class_order": list(CLASSES),
            "confusion_matrix": confusion_matrix(y, pred, labels=[0, 1, 2]).tolist()}


def bootstrap_intervals(y, pred, groups=None, repetitions=2000, seed=42):
    if repetitions < 1:
        raise ValueError("Bootstrap repetitions must be positive")
    rng = np.random.default_rng(seed)
    y, pred = np.asarray(y), np.asarray(pred)
    units = np.arange(len(y)) if groups is None else np.asarray(groups)
    unique = np.unique(units)
    members = [np.flatnonzero(units == u) for u in unique]
    values = []
    for _ in range(repetitions):
        idx = np.concatenate([members[i] for i in rng.integers(len(unique), size=len(unique))])
        # Fixed three-class denominator, including bootstrap draws missing a class.
        values.append([accuracy_score(y[idx], pred[idx]),
                       f1_score(y[idx], pred[idx], labels=[0, 1, 2], average="macro", zero_division=0)])
    bounds = np.quantile(values, [0.025, 0.975], axis=0)
    return {"unit": "patient" if groups is not None else "sample",
            "method": "percentile bootstrap of fixed predictions; excludes refit uncertainty",
            "repetitions": repetitions, "accuracy": bounds[:, 0].tolist(),
            "macro_f1": bounds[:, 1].tolist()}


def scores(p):
    ordered = np.sort(p, axis=1)
    return {"margin": 1 - (ordered[:, -1] - ordered[:, -2]),
            "entropy": -(p * np.log(np.clip(p, np.finfo(float).tiny, 1))).sum(1),
            "max_probability": 1 - p.max(1)}


def risk_coverage(errors, uncertainty):
    """Tie blocks are retained together; no label-dependent tie breaking."""
    errors, uncertainty = np.asarray(errors), np.asarray(uncertainty)
    order = np.argsort(uncertainty, kind="stable")
    sorted_u = uncertainty[order]
    ends = np.r_[np.flatnonzero(np.diff(sorted_u)) + 1, len(errors)]
    risks = np.cumsum(errors[order])[ends - 1] / ends
    coverage = ends / len(errors)
    curve = pd.DataFrame({"retained": ends, "coverage": coverage, "risk": risks,
                          "uncertainty_cutoff": sorted_u[ends - 1]})
    # Right-endpoint area on attainable coverage steps, including the first block.
    aurc = float(np.sum(np.diff(np.r_[0.0, coverage]) * risks))
    return curve, aurc


def reliability(y, p, bins=10):
    if bins < 1:
        raise ValueError("bins must be positive")
    confidence = p.max(1)
    correct = p.argmax(1) == y
    assignments = np.minimum((confidence * bins).astype(int), bins - 1)
    rows = []
    ece = 0.0
    for b in range(bins):
        mask = assignments == b
        n = int(mask.sum())
        acc, conf = (float(correct[mask].mean()), float(confidence[mask].mean())) if n else (None, None)
        if n:
            ece += n / len(y) * abs(acc - conf)
        rows.append({"bin": b, "lower": b / bins, "upper": (b + 1) / bins,
                     "n": n, "accuracy": acc, "confidence": conf})
    return pd.DataFrame(rows), float(ece)


def analyze(y, p, groups=None, repetitions=2000, seed=42):
    y = np.asarray(y)
    pred = p.argmax(1)
    errors = (pred != y).astype(int)
    rel, ece = reliability(y, p)
    summary = classification(y, pred)
    summary.update({"bootstrap_95": bootstrap_intervals(y, pred, groups, repetitions, seed),
                    "log_loss": float(log_loss(y, p, labels=[0, 1, 2])),
                    "brier_multiclass_sum": float(np.mean(np.sum((p - np.eye(3)[y]) ** 2, axis=1))),
                    "ece_10_equal_width": ece, "error_prevalence": float(errors.mean())})
    comparison, budgets, curves = [], [], []
    for name, uncertainty in scores(p).items():
        curve, aurc = risk_coverage(errors, uncertainty)
        curves.append(curve.assign(score=name))
        comparison.append({"score": name, "error_positive_class": "incorrect prediction",
                           "error_prevalence": float(errors.mean()),
                           "error_auroc": float(roc_auc_score(errors, uncertainty)) if len(np.unique(errors)) == 2 else None,
                           "error_average_precision": float(average_precision_score(errors, uncertainty)) if errors.any() else None,
                           "aurc": aurc})
        for budget in (0.05, 0.1, 0.2):
            # Largest whole uncertainty blocks within the requested maximum review count.
            max_review = int(np.floor(len(y) * budget))
            cutoff = np.sort(uncertainty)[len(y) - max_review - 1]
            review = uncertainty > cutoff
            retained = ~review
            metrics = classification(y[retained], pred[retained])
            budgets.append({"score": name, "review_budget": budget, "reviewed": int(review.sum()),
                            "coverage": float(retained.mean()), "retained_accuracy": metrics["accuracy"],
                            "retained_macro_f1": metrics["macro_f1"],
                            "error_capture": float(errors[review].sum() / errors.sum()) if errors.any() else None})
    margin = 1 - scores(p)["margin"]
    flag = margin < 0.15
    summary["historical_margin_0_15"] = {"reviewed": int(flag.sum()), "coverage": float((~flag).mean()),
                                        "error_capture": float(errors[flag].sum() / errors.sum()) if errors.any() else None,
                                        "retained": classification(y[~flag], pred[~flag])}
    return summary, pd.DataFrame(comparison), pd.DataFrame(budgets), pd.concat(curves), rel
