"""Fail closed on infeasible folds; never silently fall back from patient grouping."""
import numpy as np
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold


def make_splits(y, n_splits, seed, groups=None):
    y = np.asarray(y)
    labels, counts = np.unique(y, return_counts=True)
    if len(labels) != 3 or n_splits < 2 or counts.min() < n_splits:
        raise ValueError("Each of three classes must support the requested fold count")
    if groups is None:
        splitter = StratifiedKFold(n_splits, shuffle=True, random_state=seed)
    else:
        groups = np.asarray(groups)
        if any(len(np.unique(groups[y == c])) < n_splits for c in labels):
            raise ValueError("Too few patient groups per class for requested folds")
        splitter = StratifiedGroupKFold(n_splits, shuffle=True, random_state=seed)
    splits = list(splitter.split(np.zeros((len(y), 1)), y, groups))
    for train, test in splits:
        if set(y[train]) != set(labels) or set(y[test]) != set(labels):
            raise ValueError("A fold lacks a class; revise grouped fold design explicitly")
        if groups is not None and set(groups[train]) & set(groups[test]):
            raise ValueError("Patient overlap across folds")
    return splits


def nested_splits(y, outer=10, inner=3, seed=42, groups=None):
    result = []
    for fold, (train, test) in enumerate(make_splits(y, outer, seed, groups)):
        local_groups = None if groups is None else np.asarray(groups)[train]
        inside = make_splits(np.asarray(y)[train], inner, seed + fold + 1, local_groups)
        result.append((train, test, inside))
    return result
