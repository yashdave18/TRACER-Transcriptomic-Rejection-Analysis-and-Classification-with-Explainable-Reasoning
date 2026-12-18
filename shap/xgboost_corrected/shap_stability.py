
from pathlib import Path
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import shap

from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import LabelEncoder
from xgboost import XGBClassifier


# ==================================================
# 1. CONFIGURATION
# ==================================================

ROOT = Path(__file__).resolve().parents[2]

DATA_PATH = ROOT / "data" / "corrected" / "GSE98320_no_combat.csv"
BASE_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = BASE_DIR / "outputs" / "stability"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

N_SPLITS = 10
RANDOM_STATE = 42
TOP_K = 20

# Frozen hyperparameters from previous XGBoost analysis.
# Verify that these match your corrected evaluation notebook.
MODEL_PARAMS = {
    "n_estimators": 300,
    "max_depth": 3,
    "learning_rate": 0.1,
    "objective": "multi:softprob",
    "eval_metric": "mlogloss",
    "random_state": RANDOM_STATE,
    "n_jobs": -1,
}


# ==================================================
# 2. LOAD DATA
# ==================================================

df = pd.read_csv(DATA_PATH)

X = df.drop(columns=["sample_id", "diagnosis"])
y = df["diagnosis"]

feature_names = X.columns.astype(str).tolist()

encoder = LabelEncoder()
y_encoded = encoder.fit_transform(y)

classes = encoder.classes_.tolist()

print("Dataset shape:", X.shape)
print("Classes:", classes)

# The fold split must match the evaluation notebook
# if you want exact fold-by-fold comparability.
cv = StratifiedKFold(
    n_splits=N_SPLITS,
    shuffle=True,
    random_state=RANDOM_STATE
)


# ==================================================
# 3. SHAP ACROSS HELD-OUT FOLDS
# ==================================================

fold_importances = []
heldout_shap_values = []
heldout_indices = []

for fold, (train_idx, val_idx) in enumerate(
    cv.split(X, y_encoded), start=1
):

    print(f"\nRunning fold {fold}/{N_SPLITS}")

    X_train = X.iloc[train_idx]
    X_val = X.iloc[val_idx]

    y_train = y_encoded[train_idx]

    # Fit imputer ONLY on training fold
    imputer = SimpleImputer(
        strategy="median",
        keep_empty_features=True
    )

    X_train_processed = imputer.fit_transform(X_train)
    X_val_processed = imputer.transform(X_val)

    # Train a new model for this fold
    model = XGBClassifier(**MODEL_PARAMS)
    model.fit(X_train_processed, y_train)

    # Explain held-out validation samples
    explainer = shap.TreeExplainer(model)
    explanation = explainer(X_val_processed)

    values = np.asarray(explanation.values)

    # Expected shape: (samples, genes, classes)
    expected_shape = (
        len(val_idx),
        len(feature_names),
        len(classes)
    )

    if values.shape != expected_shape:
        raise ValueError(
            f"Fold {fold}: expected {expected_shape}, "
            f"got {values.shape}"
        )

    # Importance for each gene and class
    # Shape: (genes, classes)
    class_importance = np.abs(values).mean(axis=0)

    # Global importance averaged across classes
    global_importance = class_importance.mean(axis=1)

    for gene_idx, gene in enumerate(feature_names):

        fold_importances.append({
            "fold": fold,
            "gene": gene,
            "class": "GLOBAL",
            "mean_abs_shap": float(
                global_importance[gene_idx]
            )
        })

        for class_idx, class_name in enumerate(classes):
            fold_importances.append({
                "fold": fold,
                "gene": gene,
                "class": class_name,
                "mean_abs_shap": float(
                    class_importance[gene_idx, class_idx]
                )
            })

    heldout_shap_values.append(values)
    heldout_indices.append(val_idx)

    print(
        f"Fold {fold} complete. "
        f"Validation samples: {len(val_idx)}"
    )


# ==================================================
# 4. SAVE PER-FOLD IMPORTANCES
# ==================================================

fold_df = pd.DataFrame(fold_importances)

fold_df.to_csv(
    OUTPUT_DIR / "fold_gene_importance.csv",
    index=False
)


# ==================================================
# 5. STABILITY METRICS
# ==================================================

stability_records = []

for class_name in ["GLOBAL"] + classes:

    subset = fold_df[fold_df["class"] == class_name]

    # Matrix: genes x folds
    matrix = subset.pivot(
        index="gene",
        columns="fold",
        values="mean_abs_shap"
    )

    # Compute top-K genes separately for each fold
    top_k_counts = pd.Series(
        0,
        index=matrix.index,
        dtype=int
    )

    for fold in matrix.columns:

        top_genes = matrix[fold].nlargest(TOP_K).index
        top_k_counts.loc[top_genes] += 1

    mean_importance = matrix.mean(axis=1)
    std_importance = matrix.std(axis=1, ddof=1)

    for gene in matrix.index:

        mean_value = float(mean_importance.loc[gene])
        std_value = float(std_importance.loc[gene])

        stability_records.append({
            "gene": gene,
            "class": class_name,
            "mean_abs_shap": mean_value,
            "std_abs_shap": std_value,
            "cv_coefficient": (
                std_value / mean_value
                if mean_value > 0 else np.nan
            ),
            "top20_frequency": int(
                top_k_counts.loc[gene]
            ),
            "top20_percentage": float(
                100 * top_k_counts.loc[gene] / N_SPLITS
            )
        })

stability_df = pd.DataFrame(stability_records)

stability_df = stability_df.sort_values(
    ["class", "mean_abs_shap"],
    ascending=[True, False]
)

stability_df.to_csv(
    OUTPUT_DIR / "gene_stability_all.csv",
    index=False
)


# ==================================================
# 6. ANNOTATE USING PREVIOUS GENE MAPPING
# ==================================================

mapping_path = (
    BASE_DIR / "outputs" / "entrez_gene_mapping.csv"
)

if mapping_path.exists():

    mapping = pd.read_csv(
        mapping_path,
        dtype={"gene": str}
    )

    stability_df = stability_df.merge(
        mapping,
        on="gene",
        how="left",
        validate="many_to_one"
    )

    stability_df.to_csv(
        OUTPUT_DIR / "gene_stability_annotated.csv",
        index=False
    )

else:
    print(
        "\nGene mapping not found. "
        "Run gene_annotation.py to add symbols."
    )


# ==================================================
# 7. CLASS-SPECIFIC RESULTS AND PLOTS
# ==================================================

for class_name in ["GLOBAL"] + classes:

    subset = stability_df[
        stability_df["class"] == class_name
    ].copy()

    subset = subset.sort_values(
        "mean_abs_shap",
        ascending=False
    )

    subset.to_csv(
        OUTPUT_DIR / f"stability_{class_name}.csv",
        index=False
    )

    top20 = subset.head(TOP_K).copy()
    top20 = top20.iloc[::-1]

    if "gene_symbol" in top20.columns:
        labels = top20["gene_symbol"].fillna(
            top20["gene"]
        )
    else:
        labels = top20["gene"]

    plt.figure(figsize=(10, 8))

    plt.barh(
        labels,
        top20["mean_abs_shap"],
        xerr=top20["std_abs_shap"],
        capsize=3
    )

    plt.xlabel("Mean absolute SHAP across held-out folds")
    plt.ylabel("Gene")
    plt.title(f"SHAP stability — {class_name}")

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / f"stability_{class_name}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"\nTop 10 stable genes — {class_name}")

    columns = [
        "gene",
        "mean_abs_shap",
        "std_abs_shap",
        "top20_frequency"
    ]

    if "gene_symbol" in subset.columns:
        columns.insert(1, "gene_symbol")

    print(
        subset[columns].head(10).to_string(
            index=False
        )
    )


# ==================================================
# 8. SAVE OUT-OF-FOLD SHAP VALUES
# ==================================================

all_values = np.concatenate(
    heldout_shap_values,
    axis=0
)

all_indices = np.concatenate(
    heldout_indices,
    axis=0
)

# Restore original sample order
order = np.argsort(all_indices)

all_values = all_values[order]
all_indices = all_indices[order]

assert np.array_equal(
    all_indices,
    np.arange(len(X))
)

np.savez_compressed(
    OUTPUT_DIR / "out_of_fold_shap_values.npz",
    shap_values=all_values,
    sample_indices=all_indices,
    gene_ids=np.asarray(feature_names),
    class_names=np.asarray(classes)
)

metadata = {
    "dataset": DATA_PATH.name,
    "samples": len(X),
    "genes": len(feature_names),
    "classes": classes,
    "n_splits": N_SPLITS,
    "random_state": RANDOM_STATE,
    "top_k": TOP_K,
    "model_params": MODEL_PARAMS,
    "explanation_data": "held-out validation folds",
    "shap_scale": "raw model score"
}

with open(
    OUTPUT_DIR / "stability_metadata.json",
    "w",
    encoding="utf-8"
) as f:
    json.dump(metadata, f, indent=2)

print("\nSHAP stability analysis completed.")
print("Outputs saved to:", OUTPUT_DIR)
