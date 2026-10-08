import json

import numpy as np
import pandas as pd
import pytest
from sklearn.base import clone

from src.data import CLASSES, fresh_directory, load_cohort, load_predictions
from src.evaluation.benchmark import probability_macro_f1, run_benchmark
from src.evaluation.models import model_spec
from src.evaluation.splits import make_splits, nested_splits
from src.explainability import class_pair_contrast, summarize_pair
from src.uncertainty.metrics import (analyze, bootstrap_intervals, classification,
                                     reliability, risk_coverage)


def test_nested_groups_never_cross_boundary_and_are_repeatable():
    y = np.repeat(np.arange(3), 24)
    groups = np.repeat(np.arange(36), 2)
    a = nested_splits(y, outer=3, inner=2, groups=groups)
    b = nested_splits(y, outer=3, inner=2, groups=groups)
    tested = []
    for (train, test, inner), (_, test2, _) in zip(a, b):
        np.testing.assert_array_equal(test, test2)
        assert not set(groups[train]) & set(groups[test])
        tested.extend(test)
        for inside_train, inside_test in inner:
            assert not set(groups[train[inside_train]]) & set(groups[train[inside_test]])
            assert not set(train[inside_train]) & set(test)
    assert sorted(tested) == list(range(len(y)))


def test_insufficient_groups_fail_without_fallback():
    y = np.repeat(np.arange(3), 10)
    with pytest.raises(ValueError, match="patient groups"):
        make_splits(y, 3, 42, groups=y)


def test_pipeline_statistics_exclude_held_out_extremes():
    X = pd.DataFrame({"g1": [0., 2., np.nan, 999999.], "g2": [1., 2., 3., -999999.]})
    pipeline, _ = model_spec("ridge")
    # Fit preprocessing only; labels are irrelevant to its fit boundary.
    transforms = clone(pipeline[:-1]).fit(X.iloc[:3])
    np.testing.assert_allclose(transforms["impute"].statistics_, [1., 2.])
    np.testing.assert_allclose(transforms["scale"].mean_, [1., 2.])
    before = transforms["scale"].mean_.copy()
    transforms.transform(X.iloc[3:])
    np.testing.assert_array_equal(transforms["scale"].mean_, before)


def test_selection_uses_probability_decision_rule():
    class DisagreeingEstimator:
        classes_ = np.array([0, 1, 2])

        def predict_proba(self, X):
            return np.eye(3)

        def predict(self, X):
            return np.array([2, 2, 2])

    assert probability_macro_f1(DisagreeingEstimator(), None, np.array([0, 1, 2])) == 1


def test_argmax_order_and_invalid_probabilities(tmp_path):
    path = tmp_path / "pred.csv"
    frame = pd.DataFrame({"sample_id": ["a"], "y_true": ["NR"], "y_pred": ["NR"],
                          "P_TCMR": [0.1], "P_NR": [0.8], "P_ABMR": [0.1]})
    frame.to_csv(path, index=False)
    _, y, p = load_predictions(path)
    assert y[0] == CLASSES.index("NR") == p.argmax(1)[0]
    frame["P_NR"] = 0.7
    frame.to_csv(path, index=False)
    with pytest.raises(ValueError, match="sum to one"):
        load_predictions(path)


def test_duplicate_ids_and_metadata_not_features(tmp_path):
    path = tmp_path / "data.csv"
    frame = pd.DataFrame({"sample_id": ["a", "b"], "patient_id": ["p", "p"],
                          "diagnosis": ["NR", "ABMR"], "gene": [1., 2.]})
    frame.to_csv(path, index=False)
    _, X, _, groups = load_cohort(path)
    assert list(X) == ["gene"]
    assert groups.tolist() == ["p", "p"]
    frame.sample_id = "a"
    frame.to_csv(path, index=False)
    with pytest.raises(ValueError, match="Duplicate sample"):
        load_cohort(path)


def test_perfect_error_ranking_and_tie_invariance():
    curve, area = risk_coverage([0, 0, 1, 1], [0., 0.1, 0.8, 0.9])
    assert area == pytest.approx((0 + 0 + 1 / 3 + 0.5) / 4)
    assert curve.risk.iloc[-1] == 0.5
    _, tied_a = risk_coverage([0, 1, 0, 1], [0, 0, 1, 1])
    _, tied_b = risk_coverage([1, 0, 1, 0], [0, 0, 1, 1])
    assert tied_a == tied_b


def test_perfect_predictions_and_confidence_one_are_handled():
    y = np.array([0, 1, 2])
    p = np.eye(3)
    summary, comparison, budgets, _, rel = analyze(y, p, repetitions=10)
    assert summary["accuracy"] == 1
    assert summary["brier_multiclass_sum"] == 0
    assert comparison.error_auroc.isna().all()
    assert comparison.error_average_precision.isna().all()
    assert (budgets.reviewed == 0).all()
    assert rel.n.sum() == 3
    assert rel.n.iloc[-1] == 3


def test_review_budgets_respect_tie_blocks():
    y = np.tile([0, 1, 2], 10)
    p = np.tile([0.2, 0.5, 0.3], (30, 1))
    _, _, budgets, _, _ = analyze(y, p, repetitions=5)
    assert (budgets.reviewed == 0).all()


def test_three_class_and_subset_denominators():
    report = classification(np.array([0, 1]), np.array([0, 2]), labels=(0, 1))
    assert report["accuracy"] == 0.5
    assert report["macro_f1"] == 0.5
    assert report["confusion_matrix"][1][2] == 1  # TCMR prediction stays an error.
    assert classification(np.array([0, 1]), np.array([0, 1]))["macro_f1"] == pytest.approx(2 / 3)


def test_cluster_bootstrap_is_deterministic():
    a = bootstrap_intervals([0, 0, 1, 1, 2, 2], [0, 1, 1, 1, 2, 0], groups=[1, 1, 2, 2, 3, 3], repetitions=20)
    b = bootstrap_intervals([0, 0, 1, 1, 2, 2], [0, 1, 1, 1, 2, 0], groups=[1, 1, 2, 2, 3, 3], repetitions=20)
    assert a == b and a["unit"] == "patient"


def test_shap_contrast_subtracts_before_absolute_value():
    values = np.tile([[[2., 1., 0.], [1., -1., 0.]]], (4, 1, 1))
    contrast = class_pair_contrast(values, ("ABMR", "NR"))
    np.testing.assert_allclose(contrast[0], [1., 2.])
    summary = summarize_pair(values, ["g1", "g2"], [True, True, False, False], ("ABMR", "NR"), repetitions=5)
    assert (summary.difference_mean_abs_contrast == 0).all()


def test_cv_end_to_end_saves_each_sample_once_and_never_overwrites(tmp_path):
    rng = np.random.default_rng(42)
    y = np.repeat(np.arange(3), 12)
    frame = pd.DataFrame(rng.normal(size=(36, 4)), columns=list("abcd"))
    frame.insert(0, "diagnosis", np.array(CLASSES)[y])
    frame.insert(0, "sample_id", [f"s{i}" for i in range(36)])
    path = tmp_path / "dev.csv"
    frame.to_csv(path, index=False)
    config = json.loads(open("configs/evaluation.json").read())
    config.update(outer_folds=3, inner_folds=2)
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    output = tmp_path / "run"
    run_benchmark(path, output, config_path, ["ridge"])
    predictions, _, _ = load_predictions(output / "ridge_oof.csv")
    assert set(predictions.sample_id) == set(frame.sample_id)
    assert len(predictions) == len(frame)
    assert set(predictions.outer_fold) == {0, 1, 2}
    assert json.loads((output / "run.json").read_text())["status"] == "complete"
    with pytest.raises(FileExistsError):
        fresh_directory(output)
