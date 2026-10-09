
from pathlib import Path
import json
import platform

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import shap
import sklearn
import xgboost

from scipy.stats import spearmanr
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import LabelEncoder
from xgboost import XGBClassifier


# ==========================================================
# 1. CONFIGURATION
# ==========================================================

ROOT = Path(__file__).resolve().parents[2]
BASE = Path(__file__).resolve().parent

TRAIN_PATH = ROOT / "data/corrected/GSE98320_no_combat.csv"
EXTERNAL_PATH = ROOT / "data/corrected/GSE129166_no_combat.csv"

OUTPUT = BASE / "outputs/final"
OUTPUT.mkdir(parents=True, exist_ok=True)

CLASSES = ["ABMR", "NR", "TCMR"]
TOP_K = 20

MODEL_PARAMS = {
    "objective": "multi:softprob",
    "eval_metric": "mlogloss",
    "n_estimators": 300,
    "max_depth": 3,
    "learning_rate": 0.1,
    "random_state": 42,
    "n_jobs": -1
}

plt.rcParams.update({
    "font.size": 11,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "figure.dpi": 120,
    "savefig.dpi": 300
})


# ==========================================================
# 2. LOAD DATA
# ==========================================================

train = pd.read_csv(TRAIN_PATH)
external = pd.read_csv(EXTERNAL_PATH)

features = [
    c for c in train.columns
    if c not in ["sample_id", "diagnosis"]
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

X_train = train[features].apply(pd.to_numeric)
X_external = external[features].apply(pd.to_numeric)

encoder = LabelEncoder()
y_train = encoder.fit_transform(train["diagnosis"])

if encoder.classes_.tolist() != CLASSES:
    raise ValueError(
        f"Unexpected class order: {encoder.classes_}"
    )

if not external["diagnosis"].isin(CLASSES).all():
    raise ValueError("Unknown external diagnosis detected")

imputer = SimpleImputer(strategy="median")

X_train_imp = imputer.fit_transform(X_train)
X_external_imp = imputer.transform(X_external)

if X_train_imp.shape[1] != len(features):
    raise ValueError("Training feature count changed")

if X_external_imp.shape[1] != len(features):
    raise ValueError("External feature count changed")


# ==========================================================
# 3. TRAIN MODEL AND CALCULATE SHAP
# ==========================================================

model = XGBClassifier(**MODEL_PARAMS)
model.fit(X_train_imp, y_train)

explainer = shap.TreeExplainer(model)

train_shap = np.asarray(
    explainer(X_train_imp).values
)

external_shap = np.asarray(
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

assert train_shap.shape == expected_train
assert external_shap.shape == expected_external

print("Training SHAP:", train_shap.shape)
print("External SHAP:", external_shap.shape)


# ==========================================================
# 4. GENE ANNOTATIONS
# ==========================================================

mapping_path = BASE / "outputs/entrez_gene_mapping.csv"

symbols = {}

if mapping_path.exists():
    mapping = pd.read_csv(mapping_path, dtype=str)

    if {"gene", "gene_symbol"}.issubset(mapping.columns):
        symbols = dict(
            zip(mapping["gene"], mapping["gene_symbol"])
        )


def get_symbol(gene):
    symbol = symbols.get(str(gene))

    if symbol is None or pd.isna(symbol) or not symbol:
        return str(gene)

    return str(symbol)


# ==========================================================
# 5. SHAP IMPORTANCE FUNCTION
# ==========================================================

def get_importance(values, class_name):

    if class_name == "GLOBAL":
        return np.abs(values).mean(axis=(0, 2))

    idx = CLASSES.index(class_name)

    return np.abs(values[:, :, idx]).mean(axis=0)


def make_comparison(class_name):

    train_imp = get_importance(train_shap, class_name)
    external_imp = get_importance(external_shap, class_name)

    df = pd.DataFrame({
        "gene": features,
        "gene_symbol": [get_symbol(g) for g in features],
        "train_importance": train_imp,
        "external_importance": external_imp
    })

    df["train_rank"] = df["train_importance"].rank(
        ascending=False, method="min"
    )

    df["external_rank"] = df["external_importance"].rank(
        ascending=False, method="min"
    )

    return df


comparisons = {
    name: make_comparison(name)
    for name in ["GLOBAL"] + CLASSES
}


# ==========================================================
# 6. GLOBAL COMPARISON FIGURE
# ==========================================================

global_df = comparisons["GLOBAL"]

top = global_df.nlargest(
    15, "train_importance"
).sort_values("train_importance")

y = np.arange(len(top))
bar_height = 0.38

fig, ax = plt.subplots(figsize=(11, 8))

ax.barh(
    y - bar_height / 2,
    top["train_importance"],
    height=bar_height,
    label="Training cohort"
)

ax.barh(
    y + bar_height / 2,
    top["external_importance"],
    height=bar_height,
    label="External cohort"
)

ax.set_yticks(y)
ax.set_yticklabels(top["gene_symbol"])

ax.set_xlabel("Mean absolute SHAP value")
ax.set_title("Global gene importance across cohorts")
ax.legend()

fig.tight_layout()
fig.savefig(OUTPUT / "global_comparison.png")
plt.close(fig)


# ==========================================================
# 7. TOP-20 OVERLAP + RANK CORRELATIONS
# ==========================================================

summary = []

for name, df in comparisons.items():

    rho, _ = spearmanr(
        df["train_importance"],
        df["external_importance"]
    )

    train_top = set(
        df.nlargest(TOP_K, "train_importance")["gene"]
    )

    external_top = set(
        df.nlargest(TOP_K, "external_importance")["gene"]
    )

    overlap = len(train_top & external_top)

    summary.append({
        "class": name,
        "spearman_rho": rho,
        "top20_overlap": overlap,
        "top20_percentage": 100 * overlap / TOP_K
    })

summary_df = pd.DataFrame(summary)
summary_df.to_csv(
    OUTPUT / "cohort_comparison_summary.csv",
    index=False
)

fig, ax = plt.subplots(figsize=(8, 5))

bars = ax.bar(
    summary_df["class"],
    summary_df["top20_percentage"]
)

ax.set_ylim(0, 105)
ax.set_ylabel("Top-20 overlap (%)")
ax.set_title("Top-20 gene overlap across cohorts")

for bar, value in zip(
    bars, summary_df["top20_percentage"]
):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        value + 2,
        f"{value:.0f}%",
        ha="center"
    )

fig.tight_layout()
fig.savefig(OUTPUT / "top20_overlap.png")
plt.close(fig)


fig, ax = plt.subplots(figsize=(8, 5))

bars = ax.bar(
    summary_df["class"],
    summary_df["spearman_rho"]
)

ax.set_ylim(0, 1.05)
ax.set_ylabel("Spearman rank correlation")
ax.set_title("Gene-importance ranking consistency")

for bar, value in zip(
    bars, summary_df["spearman_rho"]
):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        value + 0.015,
        f"{value:.3f}",
        ha="center"
    )

fig.tight_layout()
fig.savefig(OUTPUT / "rank_correlation.png")
plt.close(fig)


# ==========================================================
# 8. CLASS-SPECIFIC COMPARISON FIGURE
# ==========================================================

fig, axes = plt.subplots(
    1, 3,
    figsize=(19, 7)
)

for ax, class_name in zip(axes, CLASSES):

    df = comparisons[class_name]

    top = df.nlargest(
        10, "train_importance"
    ).sort_values("train_importance")

    y = np.arange(len(top))

    ax.barh(
        y - 0.18,
        top["train_importance"],
        height=0.36,
        label="Training"
    )

    ax.barh(
        y + 0.18,
        top["external_importance"],
        height=0.36,
        label="External"
    )

    ax.set_yticks(y)
    ax.set_yticklabels(top["gene_symbol"])
    ax.set_title(class_name)
    ax.set_xlabel("Mean absolute SHAP")

axes[0].legend()

fig.suptitle(
    "Class-output SHAP importance across cohorts",
    fontsize=15
)

fig.tight_layout()
fig.savefig(
    OUTPUT / "class_specific_comparison.png",
    bbox_inches="tight"
)
plt.close(fig)


# ==========================================================
# 9. LABEL-STRATIFIED EXTERNAL SHAP
# ==========================================================

stratified_records = []

for diagnosis in CLASSES:

    mask = (
        external["diagnosis"].to_numpy()
        == diagnosis
    )

    n_samples = int(mask.sum())

    if n_samples == 0:
        continue

    class_idx = CLASSES.index(diagnosis)

    # Only true-diagnosis samples, and their matching
    # class-output SHAP values
    subset_values = external_shap[
        mask, :, class_idx
    ]

    importance = np.abs(
        subset_values
    ).mean(axis=0)

    df = pd.DataFrame({
        "gene": features,
        "gene_symbol": [get_symbol(g) for g in features],
        "diagnosis": diagnosis,
        "n_samples": n_samples,
        "mean_abs_shap": importance
    })

    df = df.sort_values(
        "mean_abs_shap",
        ascending=False
    )

    df.to_csv(
        OUTPUT / f"label_stratified_{diagnosis}.csv",
        index=False
    )

    stratified_records.append(df)

    top = df.head(15).iloc[::-1]

    fig, ax = plt.subplots(figsize=(9, 7))

    ax.barh(
        top["gene_symbol"],
        top["mean_abs_shap"]
    )

    ax.set_xlabel("Mean absolute SHAP")
    ax.set_title(
        f"True {diagnosis} samples (n={n_samples})"
    )

    fig.tight_layout()
    fig.savefig(
        OUTPUT / f"label_stratified_{diagnosis}.png"
    )
    plt.close(fig)

    print(f"\nTrue {diagnosis}: n={n_samples}")
    print(
        df[["gene_symbol", "mean_abs_shap"]]
        .head(10)
        .to_string(index=False)
    )

pd.concat(
    stratified_records,
    ignore_index=True
).to_csv(
    OUTPUT / "label_stratified_shap.csv",
    index=False
)


# ==========================================================
# 10. REPRODUCIBILITY METADATA
# ==========================================================

metadata = {
    "training_dataset": TRAIN_PATH.name,
    "external_dataset": EXTERNAL_PATH.name,
    "training_samples": len(train),
    "external_samples": len(external),
    "n_features": len(features),
    "class_order": CLASSES,
    "model_parameters": MODEL_PARAMS,
    "imputation": "median, fitted on training cohort",
    "shap_explainer": "TreeExplainer",
    "shap_scale": "raw model output",
    "external_data_used_for_training": False,
    "python_version": platform.python_version(),
    "numpy_version": np.__version__,
    "pandas_version": pd.__version__,
    "sklearn_version": sklearn.__version__,
    "xgboost_version": xgboost.__version__,
    "shap_version": shap.__version__,
    "limitations": [
        "External TCMR has only two true-label samples",
        "Cross-cohort SHAP uses the same fitted model",
        "Feature importance is not causal evidence",
        "Model parameters were selected in earlier analysis"
    ]
}

with open(
    OUTPUT / "reproducibility.json",
    "w",
    encoding="utf-8"
) as f:
    json.dump(metadata, f, indent=2)

print("\n=== COHORT COMPARISON ===")
print(summary_df.to_string(index=False))

print("\nFinal SHAP analysis completed.")
print("Outputs:", OUTPUT)
