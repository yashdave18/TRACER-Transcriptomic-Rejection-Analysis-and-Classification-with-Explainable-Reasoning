"""Class-pair attribution summaries; not a replacement for fold-specific SHAP fitting."""
import numpy as np
import pandas as pd

from src.data import CLASSES


def class_pair_contrast(shap_values, pair):
    """phi(a) - phi(b) for a fixed, ordered class pair before absolute values."""
    values = np.asarray(shap_values, dtype=float)
    if values.ndim != 3 or values.shape[2] != 3 or not np.isfinite(values).all():
        raise ValueError("Expected finite SHAP array: samples x genes x three classes")
    if len(pair) != 2 or pair[0] == pair[1] or not set(pair).issubset(CLASSES):
        raise ValueError("Specify two distinct classes in the declared class order")
    return values[:, :, CLASSES.index(pair[0])] - values[:, :, CLASSES.index(pair[1])]


def summarize_pair(shap_values, genes, low_confidence, pair, repetitions=2000, seed=42):
    """Input must already be restricted to this same pair in both comparison groups.

    Sample bootstrap only; repeated patients require a clustered extension before use.
    Intervals describe fixed model attributions, not model-refit/background stability.
    """
    contrast = np.abs(class_pair_contrast(shap_values, pair))
    mask = np.asarray(low_confidence, dtype=bool)
    if len(mask) != len(contrast) or len(genes) != contrast.shape[1] or len(set(genes)) != len(genes):
        raise ValueError("Sample mask and unique gene order must align with SHAP values")
    if mask.sum() < 2 or (~mask).sum() < 2 or repetitions < 1:
        raise ValueError("At least two samples per comparison group and positive repetitions required")
    low, high = contrast[mask], contrast[~mask]
    rng = np.random.default_rng(seed)
    differences = np.array([low[rng.integers(len(low), size=len(low))].mean(0)
                            - high[rng.integers(len(high), size=len(high))].mean(0)
                            for _ in range(repetitions)])
    lo, hi = np.quantile(differences, [0.025, 0.975], axis=0)
    return pd.DataFrame({"gene": genes, "class_a": pair[0], "class_b": pair[1],
                         "n_low": len(low), "n_other": len(high),
                         "difference_mean_abs_contrast": low.mean(0) - high.mean(0),
                         "bootstrap_lower": lo, "bootstrap_upper": hi}).sort_values(
                             "difference_mean_abs_contrast", ascending=False)
