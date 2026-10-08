# Evaluation protocol v2

Status: retrospective protocol for sensitivity experiments; dated 8 October 2026. [Executable configuration](../configs/evaluation.json).

## Population, inputs and estimand

Use GSE98320 for development. Require explicit `sample_id`, `diagnosis`, numeric gene columns and optional complete `patient_id`. Class/probability order is **ABMR, NR, TCMR**. Do not infer labels from numeric codes or silently discard unknown diagnoses. Patient IDs are metadata, never model features. Duplicate sample IDs, unknown labels, infinite values and entirely missing features fail validation.

The available 767-gene matrices have already undergone cross-cohort processing. The implemented runner therefore accepts only the `historical_pooled_combat` setting. Its estimates measure downstream model sensitivity conditional on those matrices. Fold-local imputation/scaling cannot undo upstream pooled ComBat or preprocessing exposure to held-out expression. No inductive claim is supported.

GSE129166 is historically inspected external data. Future reanalysis of it is retrospective, even if code now isolates it. Only a separately eligible, previously unused cohort can support a new locked test. Molecular archetype development labels and histological external labels are distinct reference standards; document both rather than calling them equivalent clinical truth.

## Splitting and model selection

Use 10 stratified outer folds and 3 stratified inner folds with seed 42. Inner seeds are `42 + outer_fold_index + 1`. When complete patient IDs exist, both levels use stratified grouped splits and explicitly verify group disjointness and representation of all classes. Fail rather than reduce folds or fall back to sample splitting. Stratification with groups is not always feasible; revise the protocol before running if it fails. [Splitter documentation](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.StratifiedGroupKFold.html).

All requested models share materialized outer and inner splits. A pipeline fits median imputation and standard scaling inside each inner-training partition, then refits within outer training. Empty columns arising within a training fold are retained by the imputer. No external path is accepted by the benchmark command. Save sample IDs, outer assignments, inner validation assignments, probabilities, search results, parameters, warnings, environment and input/source hashes.

Select hyperparameters by inner macro-F1 over all three fixed classes. Predictions are the class at the largest probability, with the declared class order breaking exact ties; this same rule is used in inner scoring and outer evaluation. The first candidate in `ParameterGrid` order wins exact hyperparameter ties. Select among requested models by pooled outer OOF macro-F1; exact ties follow lasso, ridge, SVM, random forest, XGBoost, MLP, TabPFN. A one-model run selects nothing beyond that comparator. The selected winner's OOF estimate is subject to selection optimism; do not present it as an unbiased estimate of the entire model-selection procedure.

Search grids are defined in `src/evaluation/models.py` and saved in each run. They differ from historical notebook budgets, so the ridge run is a revised sensitivity experiment, not an exact baseline reproduction. All predictions are uncalibrated except SVC's internal probability fitting. That SVC procedure is not a separate, independently evaluated calibration study. Optional TabPFN is a default-only comparator and requires checkpoint/device documentation before a publishable run.

## Metrics and uncertainty

Report accuracy, three-class macro-F1, balanced accuracy, per-class precision/recall/F1/support and a confusion matrix with true rows and predicted columns. Zero-denominator per-class metrics are set to zero and must be interpreted alongside support; balanced accuracy averages recall over represented true classes.

For external evaluation, the primary population is all eligible samples. A separate NR/ABMR subset uses a two-class macro-F1 denominator while retaining TCMR as an allowed prediction and counting it as an error. Do not renormalize probabilities to two classes. With only two TCMR observations, external TCMR findings remain exploratory. The full locked external workflow is not implemented yet.

Higher values indicate greater uncertainty:

- Margin uncertainty: `1 - (p_top1 - p_top2)`.
- Entropy: `-sum(p * log(p))`, natural logarithms, with `0 log 0 = 0`.
- Maximum-probability uncertainty: `1 - max(p)`.

Error AUROC treats incorrect predictions as positive. Report average precision (the stepwise precision-recall summary) with error prevalence; do not silently substitute trapezoidal PR area. AUROC is undefined when all predictions have the same error status. Average precision is undefined when no errors occur. Write `null`/blank values, not fabricated zero scores.

Risk–coverage retains least-uncertain cases. Equal uncertainty values enter together; curves cannot depend on the order of labels within tied scores. AURC is the sum of right-endpoint risk times each attainable coverage increment, including the first block. Smaller is better. Review budgets use whole tied blocks without exceeding `floor(n * budget)` reviewed samples. They are descriptive cohort ranks, **not locked deployment cutoffs**. Actual coverage can therefore exceed the nominal target. Do not select thresholds using external outcomes.

Report log loss, multiclass Brier score `mean(sum_k((p_k - y_k)^2))` without dividing by three, and top-label ECE with ten equal-width bins. Include confidence 1.0 in the final bin and export bin counts. Accept probability serialization error only within absolute sum tolerance 1e-6, then normalize each accepted row; reject larger errors. Reliability diagnostics are not evidence that a calibration model was trained.

Bootstrap 2,000 times with seed 42, sampling patients with replacement when IDs exist or samples otherwise. Retain all biopsies of each sampled patient. Export percentile 95% intervals for accuracy and fixed-three-class macro-F1. These intervals condition on saved predictions and exclude model refitting, fold dependence, selection uncertainty and unknown clustering. They are exploratory when patient IDs are unavailable. Paired model/uncertainty superiority tests and per-class confidence intervals remain pending.

## Explanation and biological analysis

Explain class probabilities with class order explicitly aligned. For a fixed pair `(a,b)`, calculate `phi_g(a) - phi_g(b)` before taking absolute values. Compare low-confidence and other cases restricted to the same pair, never a pooled mixture of changing runner-up classes. For OOF errors use their fold-specific model and a background drawn only from that model's training partition.

The implemented helper reports bootstrap intervals for differences in mean absolute contrasts using fixed attributions; it does not establish refit/background stability. Grouped bootstrap must be added before applying it to repeated patients. Prespecify backgrounds of 15, 30 and 60 representatives and at least five seeds as sensitivity analyses; record top-20 overlap and rank correlation across refits/backgrounds. These experiments are planned, not run.

Construct biological gene lists only after assessing stability. Use measured and successfully annotated panel genes as the enrichment universe, version the ontology/pathway database, test the complete prespecified pathway family, apply Benjamini–Hochberg FDR correction and report overlap/effect sizes. Do not call model attribution differential expression or causality.
