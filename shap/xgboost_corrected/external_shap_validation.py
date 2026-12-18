
from pathlib import Path
import json

import numpy as np
import pandas as pd
import shap

from scipy.stats import spearmanr
from sklearn.impute import SimpleImputer
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score
)
from sklearn.preprocessing import LabelEncoder
from xgboost import XGBClassifier


# -----------------------------------------
# 1. PATHS
# -----------------------------------------

ROOT = Path(__file__).resolve().parents[2]
BASE = Path(__file__).resolve().parent

TRAIN_PATH = ROOT / "data/corrected/GSE98320_no_combat.csv"
EXTERNAL_PATH = ROOT / "data/corrected/GSE129166_no_combat.csv"

OUTPUT = BASE / "outputs/external"
OUTPUT.mkdir(parents=True, exist_ok=True)

CLASSES = ["ABMR", "NR", "TCMR"]
TOP_K = 20


# -----------------------------------------
# 2. LOAD AND ALIGN DATA
# -----------------------------------------

train = pd.read_csv(TRAIN_PATH)
external = pd.read_csv(EXTERNAL_PATH)

features = [
    c for c in train.columns
    if c not in ("sample_id", "diagnosis")
]

missing = sorted(set(features) - set(external.columns))
extra = sorted(
    set(external.columns) -
    set(features) -
    {"sample_id", "diagnosis"}
)

if missing or extra:
    raise ValueError(
        f"Gene mismatch: missing={missing}, extra={extra}"
    )

X_train = train[features].apply(
    pd.to_numeric, errors="raise"
)
X_external = external[features].apply(
    pd.to_numeric, errors="raise"
)

encoder = LabelEncoder()
y_train = encoder.fit_transform(train["diagnosis"])

if encoder.classes_.tolist() != CLASSES:
    raise ValueError(
        f"Unexpected training classes: {encoder.classes_}"
    )

unknown_labels = (
    set(external["diagnosis"]) - set(CLASSES)
)

if unknown_labels:
    raise ValueError(
        f"Unknown external labels: {unknown_labels}"
    )

y_external = encoder.transform(external["diagnosis"])

print("Training:", X_train.shape)
print("External:", X_external.shape)
print("Classes:", encoder.classes_.tolist())
print("External class counts:")
print(external["diagnosis"].value_counts())


# -----------------------------------------
# 3. TRAIN-ONLY PREPROCESSING
# -----------------------------------------

imputer = SimpleImputer(strategy="median")

X_train_imp = imputer.fit_transform(X_train)
X_external_imp = imputer.transform(X_external)

if X_train_imp.shape[1] != len(features):
    raise ValueError("Training features were dropped.")

if X_external_imp.shape[1] != len(features):
    raise ValueError("External features were dropped.")


# -----------------------------------------
# 4. TRAIN FROZEN XGBOOST MODEL
# -----------------------------------------

model = XGBClassifier(
    objective="multi:softprob",
    eval_metric="mlogloss",
    n_estimators=300,
    max_depth=3,
    learning_rate=0.1,
    random_state=42,
    n_jobs=-1
)

model.fit(X_train_imp, y_train)

pred = model.predict(X_external_imp)

metrics = {
    "accuracy": float(
        accuracy_score(y_external, pred)
    ),
    "macro_f1": float(
        f1_score(
            y_external,
            pred,
            labels=np.arange(len(CLASSES)),
            average="macro",
            zero_division=0
        )
    ),
    "classification_report": classification_report(
        y_external,
        pred,
        labels=np.arange(len(CLASSES)),
        target_names=CLASSES,
        zero_division=0,
        output_dict=True
    ),
    "confusion_matrix": confusion_matrix(
        y_external,
        pred,
        labels=np.arange(len(CLASSES))
    ).tolist()
}

with open(
    OUTPUT / "external_performance.json",
    "w",
    encoding="utf-8"
) as f:
    json.dump(metrics, f, indent=2)

print("\nExternal accuracy:", metrics["accuracy"])
print("External macro-F1:", metrics["macro_f1"])
print(
    classification_report(
        y_external,
        pred,
        labels=np.arange(len(CLASSES)),
        target_names=CLASSES,
        zero_division=0
    )
)


# -----------------------------------------
# 5. EXTERNAL SHAP VALUES
# -----------------------------------------

explainer = shap.TreeExplainer(model)

train_values = np.asarray(
    explainer(X_train_imp).values
)

external_values = np.asarray(
    explainer(X_external_imp).values
)

expected_train = (
    len(train),
    len(features),
    len(CLASSES)
)

expected_external = (
    len(external),
    len(features),
    len(CLASSES)
)

if train_values.shape != expected_train:
    raise ValueError(
        f"Unexpected train SHAP shape: "
        f"{train_values.shape}"
    )

if external_values.shape != expected_external:
    raise ValueError(
        f"Unexpected external SHAP shape: "
        f"{external_values.shape}"
    )

print("Train SHAP:", train_values.shape)
print("External SHAP:", external_values.shape)


# -----------------------------------------
# 6. GENE SYMBOL MAPPING
# -----------------------------------------

mapping_path = (
    BASE / "outputs/entrez_gene_mapping.csv"
)

symbols = {}

if mapping_path.exists():
    mapping = pd.read_csv(
        mapping_path,
        dtype=str
    )

    if {"gene", "gene_symbol"}.issubset(mapping.columns):
        symbols = dict(
            zip(
                mapping["gene"],
                mapping["gene_symbol"]
            )
        )

# Use gene ID as fallback
def gene_symbol(gene):
    symbol = symbols.get(str(gene))
    return symbol if pd.notna(symbol) and symbol else str(gene)


# -----------------------------------------
# 7. RANKING COMPARISON
# -----------------------------------------

records = []

for class_idx, class_name in enumerate(
    ["GLOBAL"] + CLASSES
):

    if class_name == "GLOBAL":
        train_imp = np.abs(
            train_values
        ).mean(axis=(0, 2))

        external_imp = np.abs(
            external_values
        ).mean(axis=(0, 2))

    else:
        actual_idx = CLASSES.index(class_name)

        train_imp = np.abs(
            train_values[:, :, actual_idx]
        ).mean(axis=0)

        external_imp = np.abs(
            external_values[:, :, actual_idx]
        ).mean(axis=0)

    comparison = pd.DataFrame({
        "gene": features,
        "train_mean_abs_shap": train_imp,
        "external_mean_abs_shap": external_imp
    })

    comparison["gene_symbol"] = comparison[
        "gene"
    ].map(gene_symbol)

    comparison["train_rank"] = comparison[
        "train_mean_abs_shap"
    ].rank(
        ascending=False,
        method="min"
    )

    comparison["external_rank"] = comparison[
        "external_mean_abs_shap"
    ].rank(
        ascending=False,
        method="min"
    )

    rho, pvalue = spearmanr(
        train_imp,
        external_imp
    )

    train_top = set(
        comparison.nlargest(
            TOP_K,
            "train_mean_abs_shap"
        )["gene"]
    )

    external_top = set(
        comparison.nlargest(
            TOP_K,
            "external_mean_abs_shap"
        )["gene"]
    )

    overlap = train_top & external_top

    comparison["in_both_top20"] = (
        comparison["gene"].isin(overlap)
    )

    comparison = comparison.sort_values(
        "external_mean_abs_shap",
        ascending=False
    )

    comparison.to_csv(
        OUTPUT / f"gene_comparison_{class_name}.csv",
        index=False
    )

    records.append({
        "class": class_name,
        "spearman_rho": (
            float(rho) if np.isfinite(rho) else None
        ),
        "spearman_pvalue": (
            float(pvalue) if np.isfinite(pvalue) else None
        ),
        "top20_overlap": len(overlap),
        "top20_overlap_percentage": (
            100 * len(overlap) / TOP_K
        )
    })

    print(f"\n{class_name}")
    print("Spearman rho:", rho)
    print("Top-20 overlap:", len(overlap), "/ 20")

    print(
        comparison[
            [
                "gene_symbol",
                "train_rank",
                "external_rank",
                "external_mean_abs_shap"
            ]
        ].head(10).to_string(index=False)
    )


# -----------------------------------------
# 8. SAVE SUMMARY
# -----------------------------------------

summary = pd.DataFrame(records)

summary.to_csv(
    OUTPUT / "external_shap_summary.csv",
    index=False
)

print("\n=== FINAL SUMMARY ===")
print(summary.to_string(index=False))

print("\nOutputs saved to:", OUTPUT)
