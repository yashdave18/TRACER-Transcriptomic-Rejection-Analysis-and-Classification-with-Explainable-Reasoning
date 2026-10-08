# Implementation status against the research plan

Updated 8 October 2026. This is an evidence ledger, not a claim that the ten-phase study is complete.

| Plan phase | Delivered | Still required |
|---|---|---|
| 1. Baseline audit | Local snapshot, checksums, cohort/prediction audit, source-code findings, historical metrics reproduced from probabilities | Historical training reproduction, complete original environment/checkpoint, raw provenance, manuscript archive and prediction/fold exports for other models |
| 2. Data/evaluation redesign | Input validation, identical nested folds, group-aware splitting when IDs exist, fold-local imputation/scaling, harmonization audit | Raw preparation, patient linkage, validated harmonization and panel reconstruction |
| 3. Training/evaluation | Seven model specifications, macro-F1 selection, saved folds/probabilities/searches, complete ridge 10×3 sensitivity run | Full seven-model benchmark, model refit/lock and full/subset external evaluation workflow |
| 4. External evidence | Source-linked preliminary cohort screening | Metadata downloads, independent-patient verification, final eligibility and TCMR validation |
| 5. Uncertainty | Margin/entropy/max-probability, error AUROC/average precision, tie-aware AURC, review budgets, calibration diagnostics, accuracy/F1 bootstrap, historical plots/tables | Independently evaluated calibration, frozen deployment thresholds, paired/class-specific inference and external testing |
| 6. SHAP | Historical ranking audit, fixed-pair contrast helper with descriptive bootstrap intervals | Fold-specific SHAP generation, group-aware inference, model/background stability and composition-matched comparisons |
| 7. Biology | Prespecified measured-gene universe and FDR policy | Stable gene list, versioned pathway resources and actual enrichment |
| 8. Robustness | Reproducible experiment outputs and sensitivity protocol | Matched ablations and inferential comparisons |
| 9. Manuscript | Revised research direction and evidence-qualified manuscript text | Complete results, journal formatting and source manuscript integration |
| 10. Reproducibility | Executable CLI, dependency list, source/data hashes, regression checks | Portable raw-data build, optional model checkpoint pinning and independent review |

Verification includes the test suite and a real 1,181-sample, 767-gene ridge experiment. That experiment obtained accuracy **90.26%**, macro-F1 **86.27%**, balanced accuracy **85.34%**, with no recorded fit warnings. It used a revised three-value C grid and macro-F1 selection; neither improvement nor deterioration relative to historical protocols can be assigned to a single methodological change.

Full local ridge artifacts are in ignored `results/runs/ridge_transductive_v2_verified/`. A portable summary and run metadata are retained in `results/revised_sensitivity/`; model fit artifacts are not publication-ready independent evidence. TabPFN is not installed in the audited environment. Optional XGBoost/TabPFN integrations need their own complete runs, and TabPFN checkpoint identity must be recorded before publishing.

No original notebooks, expression matrices, historical predictions or figures were overwritten. The plan remains an open roadmap; all pending work above is explicit.
