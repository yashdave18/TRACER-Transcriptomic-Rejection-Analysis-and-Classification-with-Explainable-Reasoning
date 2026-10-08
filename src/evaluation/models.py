"""Modest, prespecified search spaces; optional packages never silently skipped."""
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

MODEL_ORDER = ("lasso", "ridge", "svm", "random_forest", "xgboost", "mlp", "tabpfn")


def model_spec(name, seed=42):
    if name in ("lasso", "ridge"):
        model = LogisticRegression(penalty="l1" if name == "lasso" else "l2",
                                   solver="saga" if name == "lasso" else "lbfgs",
                                   max_iter=5000, random_state=seed)
        grid = {"model__C": [0.01, 0.1, 1.0]}
    elif name == "svm":
        model = SVC(probability=True, random_state=seed)
        grid = {"model__C": [0.1, 1.0, 10.0], "model__gamma": ["scale"]}
    elif name == "random_forest":
        model = RandomForestClassifier(n_estimators=300, n_jobs=1, random_state=seed)
        grid = {"model__max_depth": [None, 10], "model__min_samples_leaf": [1, 3]}
    elif name == "mlp":
        # No ungrouped early-stopping holdout hidden within a grouped experiment.
        model = MLPClassifier(max_iter=1000, early_stopping=False, random_state=seed)
        grid = {"model__hidden_layer_sizes": [(64,), (128,)], "model__alpha": [0.001, 0.01]}
    elif name == "xgboost":
        from xgboost import XGBClassifier
        model = XGBClassifier(n_estimators=300, objective="multi:softprob", num_class=3,
                              eval_metric="mlogloss", n_jobs=1, random_state=seed)
        grid = {"model__max_depth": [2, 4], "model__learning_rate": [0.03, 0.1]}
    elif name == "tabpfn":
        from tabpfn import TabPFNClassifier
        model = TabPFNClassifier(device="cpu", random_state=seed)
        grid = {}  # Explicit default-only comparator; record checkpoint before publication.
    else:
        raise ValueError(f"Unknown model {name}; choose from {MODEL_ORDER}")
    return Pipeline([("impute", SimpleImputer(strategy="median", keep_empty_features=True)),
                     ("scale", StandardScaler()), ("model", model)]), grid
