from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import shap

from xgboost import XGBClassifier
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import LabelEncoder


# -----------------------------------
# 1. Paths
# -----------------------------------

ROOT = Path(__file__).resolve().parents[2]

DATA_PATH = ROOT / "data" / "corrected" / "GSE98320_no_combat.csv"
OUTPUT_DIR = Path(__file__).resolve().parent / "outputs"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# -----------------------------------
# 2. Load training data
# -----------------------------------

df = pd.read_csv(DATA_PATH)

X = df.drop(columns=["sample_id", "diagnosis"])
y = df["diagnosis"]

feature_names = X.columns.tolist()

encoder = LabelEncoder()
y_encoded = encoder.fit_transform(y)

print("Dataset:", X.shape)
print("Classes:", encoder.classes_)


# -----------------------------------
# 3. Preprocessing
# -----------------------------------

imputer = SimpleImputer(strategy="median")

X_processed = imputer.fit_transform(X)

assert X_processed.shape[1] == len(feature_names)


# -----------------------------------
# 4. Train frozen XGBoost model
# -----------------------------------

model = XGBClassifier(
    objective="multi:softprob",
    eval_metric="mlogloss",
    n_estimators=300,
    max_depth=3,
    learning_rate=0.1,
    random_state=42,
    n_jobs=-1
)

model.fit(X_processed, y_encoded)

print("XGBoost model fitted.")


# -----------------------------------
# 5. SHAP analysis
# -----------------------------------

explainer = shap.TreeExplainer(model)

shap_values = explainer(X_processed)

print("SHAP values shape:", shap_values.values.shape)


# -----------------------------------
# 6. Global feature importance
# -----------------------------------

values = shap_values.values

# Expected multiclass shape:
# (samples, features, classes)

if values.ndim != 3:
    raise ValueError(f"Unexpected SHAP shape: {values.shape}")

global_importance = np.abs(values).mean(axis=(0, 2))

importance_df = pd.DataFrame({
    "gene": feature_names,
    "mean_abs_shap": global_importance
}).sort_values("mean_abs_shap", ascending=False)

importance_df.to_csv(
    OUTPUT_DIR / "global_gene_importance.csv",
    index=False
)

print("\nTop 20 genes:")
print(importance_df.head(20).to_string(index=False))


# -----------------------------------
# 7. Class-specific SHAP plots
# -----------------------------------

X_display = pd.DataFrame(
    X_processed,
    columns=feature_names
)

for class_idx, class_name in enumerate(encoder.classes_):

    class_shap = shap.Explanation(
        values=values[:, :, class_idx],
        base_values=shap_values.base_values[:, class_idx],
        data=X_processed,
        feature_names=feature_names
    )

    # Beeswarm plot
    shap.plots.beeswarm(
        class_shap,
        max_display=20,
        show=False
    )

    plt.title(f"SHAP — {class_name}")
    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / f"shap_beeswarm_{class_name}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    # Class-specific gene importance
    class_importance = np.abs(
        values[:, :, class_idx]
    ).mean(axis=0)

    class_df = pd.DataFrame({
        "gene": feature_names,
        "mean_abs_shap": class_importance
    }).sort_values("mean_abs_shap", ascending=False)

    class_df.to_csv(
        OUTPUT_DIR / f"gene_importance_{class_name}.csv",
        index=False
    )

print("\nSHAP analysis completed.")
print("Results saved to:", OUTPUT_DIR)