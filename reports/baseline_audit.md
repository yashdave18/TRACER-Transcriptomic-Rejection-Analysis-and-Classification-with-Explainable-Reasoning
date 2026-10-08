# Baseline audit

Audited locally on 8 October 2026 at source commit `ee72a877e4609ab60bc2b19cf28db3ed379cbb9f`. Original notebooks, CSVs and R scripts are unchanged. A no-overwrite local snapshot is in `results/baseline_v1/artifacts/`; its [checksum manifest](../results/baseline_v1/manifest.json) and [machine-readable audit](../results/baseline_v1/audit.json) are retained. Large duplicate snapshot files are ignored by Git. No Git tag was created, and the snapshot is not a substitute for an off-machine archive. No manuscript source was present to archive.

## Verified from local artifacts

| Dataset | Samples | NR | ABMR | TCMR | Genes | Missing expression values |
|---|---:|---:|---:|---:|---:|---:|
| GSE98320 | 1,181 | 774 | 326 | 81 | 767 | 0 |
| GSE129166 | 77 | 60 | 15 | 2 | 767 | 0 |

Both datasets have unique sample IDs and no exact duplicate expression rows within each cohort. Their sample ID sets are disjoint. Neither CSV includes patient IDs; patient independence and patient overlap are unknown.

The saved TabPFN predictions align exactly with all development sample IDs and labels. They reproduce accuracy 0.915326 and macro-F1 0.878595, with 49 margins below 0.15. Copies in `data/` and `results/` are byte-identical. This reproduces metric calculations from saved predictions, **not model training** or the provenance of those predictions. The saved file has no fold column.

## Code findings and implications

| Finding | Evidence | Research consequence |
|---|---|---|
| ComBat uses combined cohorts | Updated R script, `normalizeScaleDatasets`, `ComBat(..., mod = NULL)` and combined input around lines 1520–1545 | Transductive expression exposure; diagnosis/batch confounding requires analysis |
| Scaling description is inaccurate | R script defines `robustscale` twice, around lines 82 and 677; the later `dim=1` uses column medians; defaults set `scale=FALSE` | Do not describe this as established per-gene IQR scaling; verify intended orientation and reference behavior |
| Feature-count checks conflict | Updated R script requires 768 common genes around line 1712 but 767 at lines 2075–2076 | Unmodified script cannot satisfy both checkpoints; provenance of final 767-gene exports needs reconstruction |
| Imputation occurs before CV | TabPFN cell 3, XGBoost cell 2, MLP cell 2, uncertainty notebook cell 1 | Fit boundary is wrong even though current expression CSVs contain no missing values |
| Historical tuning optimizes accuracy | `GridSearchCV(scoring="accuracy")` in tuned classical-model notebooks | Revised macro-F1 selection is a changed protocol, not an exact reproduction |
| TabPFN is not a seven-model nested search equivalent | Default TabPFN notebook uses outer folds without inner hyperparameter search | Historical “identical nested CV for all seven” description is too broad |
| External scores influenced winner selection | Original README's overall score averages internal and external metrics | Historical external estimates were used in development; they cannot become untouched tests retrospectively |
| Threshold assessed on the same saved OOF outcomes | `Flag_Ambiguity.ipynb`, cells 4–6, includes selection and fallback | Historical threshold findings are exploratory; the cutoff is not independently validated |
| OOF flags explained using a full-data refit | SHAP notebook cell 3 | Explanations describe a different fitted model from each sample's OOF predictor |
| SHAP statistic is a sum of magnitudes | SHAP notebook cell 7 uses `abs(phi_pred) + abs(phi_runner)` | It is not SHAP of a probability contrast |

The initial `robustscale` uses row medians for `dim=1`, while its later redefinition uses column medians. On the gene-by-sample ComBat matrix this changes which axis is centered. Resolve against the intended method with a small known matrix before rebuilding data. The original R file also contains Colab-specific paths and interactive assumptions, so it is not presently a portable raw-data build command.

## SHAP ranking discrepancy resolved at the statistic level

`shap_aggregate_ambiguity_ranking_named.csv` ranks magnitude within ambiguous cases and places PLA1A first. `shap_ambiguous_vs_nonambiguous_comparison.csv` subtracts comparison-group magnitude and places SLAMF7 first, followed by LGALS3, POU2AF1, SDHA and BST2. These are different summaries, so different leaders are expected. No new explanation or biological validation was performed.

## Remaining baseline exit gate

All seven training runs, raw GEO/annotation checksums, exact fold provenance, original software/checkpoint versions, external sample-level predictions, and source manuscript remain unavailable or unreproduced. The baseline audit phase is **partial**, not complete. The new environment record captures this audit's environment, not the historical training environment.
