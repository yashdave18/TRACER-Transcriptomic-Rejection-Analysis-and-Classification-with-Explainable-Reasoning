# TRACER

**Transcriptomic Rejection Analysis and Classification with Explainable Reasoning** studies uncertainty in B-HOT+ kidney-transplant biopsy classification: NR (non-rejection), ABMR (antibody-mediated rejection) and TCMR (T-cell-mediated rejection).

The research revision follows [plan (1).md](plan%20%281%29.md). Start with the [research direction](reports/research_direction.md), [evaluation protocol](reports/evaluation_protocol.md) and [implementation status](reports/implementation_status.md).

## Current evidence

The historical notebooks and pooled-ComBat expression exports support **retrospective transductive analysis**, not a claim of leakage-free or deployment-compatible external validation. New code fits downstream imputation and scaling within nested-CV training partitions, but cannot undo upstream pooled preprocessing. GSE129166 influenced historical model selection and is not an untouched test cohort.

| Local dataset | Samples | NR | ABMR | TCMR | Genes |
|---|---:|---:|---:|---:|---:|
| GSE98320 development | 1,181 | 774 | 326 | 81 | 767 |
| GSE129166 historical external | 77 | 60 | 15 | 2 | 767 |

The [baseline audit](reports/baseline_audit.md) verifies these local counts and records preprocessing, selection and SHAP issues. Patient identifiers and raw-data provenance remain unresolved. Two external TCMR samples do not support stable TCMR performance claims.

Reanalysis of saved historical TabPFN probabilities reproduces **91.53% accuracy and 87.86% macro-F1**. The 0.15 margin rule flags 49 samples and captures **25 of 100 errors**, retaining 95.85% coverage with 93.37% accuracy. Margin uncertainty has error AUROC **0.9164**. These are historical, exploratory findings, not new independent validation. See [uncertainty results and figures](reports/uncertainty_findings.md).

A revised ridge 10×3 nested-CV sensitivity run completed with **90.26% accuracy and 86.27% macro-F1**. It uses macro-F1 tuning and a revised search budget. It is not directly equivalent to the historical ridge experiment and does not establish an improved classifier.

## Run the research workflow

Use Python 3.11 or later; checks ran with Python 3.13.9 and scikit-learn 1.7.2. Run commands from the repository root, preferably in a dedicated environment.

```powershell
python -m pip install -r requirements.txt
python -m pytest -q
```

Every command requires a **new output directory** and refuses to overwrite prior results. Change the output name for another run.

```powershell
# Snapshot historical inputs and audit sample-level consistency.
python -m src.cli audit --output results/runs/baseline_audit_new

# Export historical probability metrics, intervals, tables and figures.
python -m src.cli uncertainty --predictions data/tabpfn_uncertainty_results.csv --output results/runs/historical_uncertainty_new --provenance historical

# Full 10-outer / 3-inner ridge sensitivity experiment.
python -m src.cli cv --models ridge --output results/runs/ridge_new

# Analyze probabilities from that revised experiment.
python -m src.cli uncertainty --predictions results/runs/ridge_new/ridge_oof.csv --output results/runs/ridge_uncertainty_new --provenance transductive_sensitivity
```

The benchmark accepts multiple models on identical folds:

```powershell
python -m src.cli cv --models lasso ridge svm random_forest mlp --output results/runs/classical_models_new
```

Optional `xgboost` and `tabpfn` specifications require separately installed compatible packages. TabPFN is absent from the audited environment; record its version, checkpoint, license/access requirements and device before a full experiment. The optional integrations have not undergone complete benchmark runs. Missing models are never silently skipped. The seven-model rerun remains pending.

[Configuration](configs/evaluation.json) controls seeds and folds; grids live in `src/evaluation/models.py` and are saved with each run. Outputs include source/data/config hashes, environment versions, both fold levels, fitted hyperparameters, search results, warnings, OOF probabilities and a development-only comparison table. No external data path is accepted. Selecting among requested models does not constitute locked external evaluation.

## Data and metric contracts

Expression CSVs require `sample_id`, `diagnosis` and numeric gene columns. An optional complete `patient_id` activates grouping at both CV levels. Infeasible grouped folds fail rather than silently reverting to sample splitting. See [data provenance](data/README.md).

Probability CSVs require `sample_id,y_true,P_ABMR,P_NR,P_TCMR`; optional `y_pred` must agree with probability argmax. Invalid labels, duplicate samples and invalid probabilities fail validation. Probability ties follow ABMR, NR, TCMR. All three classes remain in primary macro-F1. Review budgets keep tied uncertainty blocks together and are descriptive rankings, not deployment thresholds. See [complete definitions](reports/evaluation_protocol.md).

## Research artifacts

| Location | Purpose |
|---|---|
| `models/`, `preprocessing/`, `Flag_Ambiguity.ipynb`, `shap/` | Preserved historical work |
| `results/baseline_v1/` | Snapshot, checksums and audit; large duplicate artifacts ignored by Git |
| `src/evaluation/` | Shared nested folds, fold-local pipelines and benchmarking |
| `src/uncertainty/` | Error discrimination, selective prediction, reliability and bootstrap |
| `src/explainability.py` | Fixed class-pair SHAP contrasts and descriptive intervals |
| `results/uncertainty/historical_v2/` | Recomputed historical metrics and plots |
| `results/revised_sensitivity/` | Ridge summary, probabilities, folds and provenance |
| `reports/` | Audit, protocol, research positioning, cohort screening and pending work |
| `paper/research_revision.md` | Evidence-qualified manuscript draft |
| `tests/` | Fit-boundary, patient-overlap, metric and integration checks |

The original seven-model table is preserved as [historical reported results](tables/historical_model_comparison.csv). Its overall score includes external outcomes and must not select the revised model. Historical external headline metrics used the 75-sample NR/ABMR subset. The original workbook remains unchanged.

## Remaining study gates

Reconstruct pre-ComBat data with versioned annotations, resolve scaling/feature-count inconsistencies, recover patient linkage, finish the same-fold benchmark and qualify an independent external cohort. Calibration training, locked review thresholds, fold-specific SHAP stability and enrichment remain pending. [Candidate screening](reports/external_dataset_screening.md) does not certify independence.

## Original study

van Baardwijk et al. (2022), *A Decentralized Kidney Transplant Biopsy Classifier for Transplant Rejection Developed Using Genes of the Banff-Human Organ Transplant Panel*. [Frontiers in Immunology, 13:841519](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.841519/full).
