# TRACER research revision

Working revision, 8 October 2026. Implements the priorities in [the original plan](../plan%20%281%29.md); it is not a preregistration of analyses whose results were already inspected.

## Research area and proposed contribution

**Uncertainty-aware transcriptomic classification of kidney transplant rejection under explicitly defined cross-cohort processing.** The main question is whether a model can identify decisions that merit review while preserving useful diagnostic coverage. A classifier leaderboard supports this question but does not establish the central contribution.

The original B-HOT+ study establishes a relevant comparator and explicitly identifies limited external TCMR evidence and cross-platform normalization as limitations. Its reported external AUCs must not be compared directly with TRACER accuracy or macro-F1. [Original study](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.841519/full).

| Aim | Testable question | Primary evidence | Current status |
|---|---|---|---|
| Generalization | How sensitive is three-class performance to processing and patient grouping? | Matched-fold macro-F1, per-class support, harmonization ablations | Common nested-CV runner implemented; ridge sensitivity completed; raw reconstruction and patient IDs pending |
| Selective prediction | Do uncertainty scores rank actual errors and reduce retained error at fixed review budgets? | AURC, error AUROC/average precision, retained risk and error capture | Historical probability reanalysis completed; independent validation pending |
| Interpretation | Which fixed class-pair contributions distinguish low-confidence cases, and do they replicate? | Contrast-based SHAP effects, bootstrap and refit stability, measured-panel enrichment | Contrast helper and historical ranking audit implemented; new explanations/enrichment pending |

## Hypotheses and falsification criteria

1. **Error detection:** higher uncertainty is associated with incorrect predictions. Evaluate margin, entropy and maximum-probability uncertainty on the same predictions. Failure to improve on chance discrimination or to reduce retained risk limits the review-policy claim.
2. **Coverage trade-off:** at prespecified maximum review budgets of 5%, 10% and 20%, retained risk is lower than all-sample risk. Report the actual number reviewed, residual errors, class composition and error capture. This is a descriptive policy comparison until operating thresholds are chosen independently of the evaluation outcomes.
3. **Robust molecular association:** class-pair SHAP differences persist across backgrounds and model refits. If rankings change substantially, report instability rather than nominate a biomarker. No causal or clinical-ambiguity claim follows from SHAP alone.

The present retrospective reanalysis cannot confirm these as prospectively specified hypotheses. A new independent cohort and a timestamped protocol are needed for confirmatory testing.

## Evidence that changes the manuscript now

The historical prediction file reproduces 91.53% accuracy and 87.86% macro-F1 in 1,181 samples. At the historical margin threshold of 0.15, 49 samples are flagged and **25 of 100 errors are captured**. That is a more informative statement than reporting 49 ambiguous cases alone. The retained 1,132 samples have 93.37% accuracy; 75 errors remain.

Historical uncertainty discrimination is measurable: margin AUROC 0.9164, entropy 0.9117 and maximum-probability uncertainty 0.9173. Their small differences do not establish superiority. All estimates inherit historical preprocessing and model-selection limitations. See [generated metrics](../results/uncertainty/historical_v2/metrics.json) and [analysis report](uncertainty_findings.md).

The highest overall historical ambiguous-group SHAP magnitude is PLA1A; the largest ambiguous-minus-comparison-group difference is SLAMF7. These rankings answer different questions. Neither alone identifies a molecular cause of ambiguity. The audited top difference list also contains LGALS3, SDHA and BST2, so interpreting only a selected immune-gene subset would be incomplete.

## Study boundaries and research value

Keep three evidence streams visibly separate: historical reproduction, revised transductive sensitivity analysis, and future independent evaluation. A new folder or frozen model cannot make GSE129166 an untouched test cohort: its labels and performance were already used in historical model selection.

The publishable advance should be a reproducible account of uncertainty, residual errors and molecular associations under a transparent processing regime. Claims of clinical utility require independent clinical evaluation; claims of new biomarkers require stable attribution and biological validation beyond this repository.

## Work remaining before a defensible submission

1. Reconstruct pre-ComBat expression matrices from versioned sources and resolve the two `robustscale` definitions and 768/767 feature checks. Preserve the historical script.
2. Recover patient/biopsy linkage and inspect cross-cohort overlap; regenerate grouped folds where possible.
3. Finish the same-fold seven-model experiment with pinned optional model versions and a TabPFN checkpoint, then select using development macro-F1 only.
4. Establish an admissible harmonization procedure, lock preprocessing/model/calibration/review thresholds, and evaluate a newly eligible external cohort. Report full three-class and separately scoped NR/ABMR results.
5. Generate fold-specific class-pair SHAP explanations, assess model/background stability, and perform enrichment against measured genes with FDR correction.

These tasks remain open; the implementation status is recorded in [the status report](implementation_status.md).
