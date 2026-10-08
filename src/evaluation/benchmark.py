"""Common nested folds, fold-local pipelines, saved out-of-fold probabilities."""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import f1_score
from sklearn.model_selection import GridSearchCV
from threadpoolctl import threadpool_limits

from src.data import CLASSES, environment, fresh_directory, load_cohort, sha256, write_json
from src.evaluation.models import MODEL_ORDER, model_spec
from src.evaluation.splits import nested_splits
from src.uncertainty.metrics import classification


def probability_macro_f1(estimator, X, y):
    """Use the same decision rule during selection and reported OOF evaluation.

    In particular SVC.predict can disagree with argmax(SVC.predict_proba).
    """
    pred = estimator.classes_[estimator.predict_proba(X).argmax(1)]
    return f1_score(y, pred, labels=[0, 1, 2], average="macro", zero_division=0)


def run_benchmark(data, output, config_path, models):
    config = json.loads(Path(config_path).read_text(encoding="utf-8"))
    if config["input_setting"] != "historical_pooled_combat" or config["primary_metric"] != "macro_f1":
        raise ValueError("This runner implements only the documented transductive sensitivity protocol")
    if tuple(config["classes"]) != CLASSES or tuple(config["model_tie_break"]) != MODEL_ORDER:
        raise ValueError("Protocol class order/tie-break does not match implementation")
    models = list(models)
    if not models or len(models) != len(set(models)):
        raise ValueError("Provide unique model names")
    frame, X, y, groups = load_cohort(data)
    specs = {name: model_spec(name, config["seed"]) for name in models}
    splits = nested_splits(y, config["outer_folds"], config["inner_folds"], config["seed"], groups)
    output = fresh_directory(output)
    manifest = []
    outer_assignment = np.zeros(len(y), dtype=int)
    for fold, (train, test, inside) in enumerate(splits):
        outer_assignment[test] = fold
        for inner_fold, (_, validation) in enumerate(inside):
            for row in train[validation]:
                manifest.append({"sample_id": frame.sample_id.iloc[row], "outer_fold": fold,
                                 "inner_validation_fold": inner_fold})
    outer_frame = pd.DataFrame({"sample_id": frame.sample_id, "outer_test_fold": outer_assignment})
    if groups is not None:
        outer_frame["patient_id"] = groups
    outer_frame.to_csv(output / "outer_folds.csv", index=False)
    pd.DataFrame(manifest).to_csv(output / "inner_folds.csv", index=False)
    write_json(output / "run.json", {"status": "running", "protocol": config,
               "data_path": str(Path(data).resolve()), "data_sha256": sha256(data),
               "config_sha256": sha256(config_path), "environment": environment(),
               "grouping": "patient" if groups is not None else "sample; patient independence unresolved",
               "models_requested": models,
               "search_grids": {name: grid for name, (_, grid) in specs.items()}})
    scorer = probability_macro_f1
    comparison = []
    for name in models:
        estimator, grid = specs[name]
        p = np.full((len(y), 3), np.nan)
        folds = []
        for fold, (train, test, inside) in enumerate(splits):
            print(f"{name}: outer fold {fold + 1}/{len(splits)}", flush=True)
            search = GridSearchCV(estimator, grid, cv=inside, scoring=scorer, n_jobs=1, error_score="raise")
            with warnings.catch_warnings(record=True) as caught, threadpool_limits(limits=1):
                warnings.simplefilter("always", ConvergenceWarning)
                search.fit(X.iloc[train], y[train])
                proba = search.predict_proba(X.iloc[test])
            for column, label in enumerate(search.classes_):
                p[test, int(label)] = proba[:, column]
            folds.append({"fold": fold, "best_params": search.best_params_,
                          "inner_macro_f1": float(search.best_score_),
                          "warnings": sorted(set(str(item.message) for item in caught))})
            cv_results = pd.DataFrame(search.cv_results_)
            cv_results.to_csv(output / f"{name}_fold_{fold}_search.csv", index=False)
        predictions = pd.DataFrame({"sample_id": frame.sample_id, "y_true": frame.diagnosis,
                                    "y_pred": np.array(CLASSES)[p.argmax(1)], "outer_fold": outer_assignment})
        if groups is not None:
            predictions["patient_id"] = groups
        for i, label in enumerate(CLASSES):
            predictions[f"P_{label}"] = p[:, i]
        predictions.to_csv(output / f"{name}_oof.csv", index=False)
        metrics = classification(y, p.argmax(1))
        write_json(output / f"{name}_metrics.json", metrics)
        write_json(output / f"{name}_fold_fits.json", folds)
        comparison.append({"model": name, "accuracy": metrics["accuracy"], "macro_f1": metrics["macro_f1"],
                           "balanced_accuracy": metrics["balanced_accuracy"],
                           "folds_with_warnings": sum(bool(f["warnings"]) for f in folds)})
    ranking = sorted(comparison, key=lambda row: (-row["macro_f1"], MODEL_ORDER.index(row["model"])))
    pd.DataFrame(ranking).to_csv(output / "model_comparison.csv", index=False)
    metadata = json.loads((output / "run.json").read_text())
    metadata.update({"status": "complete", "selected_model": ranking[0]["model"],
                     "selection_scope": "requested models only; pooled outer OOF macro-F1",
                     "claim_limit": "precomputed pooled ComBat; cannot establish inductive performance"})
    write_json(output / "run.json", metadata)
    return ranking
