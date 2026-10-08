# TRACER — Research Improvement and Publication Plan

**Project:** Transcriptomic Rejection Analysis and Classification with Explainable Reasoning (TRACER)  
**Starting point:** TRACER manuscript (October 2026), extending van Baardwijk et al. (2022), *A Decentralized Kidney Transplant Biopsy Classifier for Transplant Rejection Developed Using Genes of the Banff-Human Organ Transplant Panel*.  
**Goal:** Produce a reproducible, leakage-controlled, uncertainty-aware kidney transplant rejection study with defensible external validation and biologically interpretable findings.

> **Research rule:** Do not treat any reported improvement as confirmed until it has been reproduced under the revised evaluation protocol. Preserve the original results as a labeled historical baseline; never overwrite them.

## 0. Existing work and scope

The current manuscript uses GSE98320 (1,181 samples: 774 NR, 326 ABMR, 81 TCMR) and GSE129166 (77 samples: 60 NR, 15 ABMR, 2 TCMR), with 767 matched B-HOT+ genes. It compares LASSO, ridge, SVM, random forest, XGBoost, MLP and TabPFN using 10-fold outer / 3-fold inner nested CV. It reports TabPFN CV accuracy 91.53%, CV macro-F1 87.86%, and external accuracy 97.33% / macro-F1 96.03% on **75 NR/ABMR samples, excluding two TCMR samples**. It flags 49 of 1,181 training samples at prediction margin <0.15 and analyzes SHAP differences for ambiguous cases.

**Do not assume** that the existing cross-platform ComBat pipeline, combined external/CV model ranking, or uncertainty threshold provides an unbiased estimate of deployable performance. The original 2022 study is an important baseline, not a guarantee that every processing choice is optimal.

### Primary research questions

1. How well do B-HOT+ classifiers generalize to independently collected kidney-biopsy transcriptomic data under a clearly specified harmonization protocol?
2. Can sample-level uncertainty scores identify misclassifications and support a reliable *review/abstain* policy?
3. Which transcriptomic signals are associated with ambiguity between particular rejection categories, and are those findings stable and biologically coherent?

### Success criteria

- [ ] No external test outcomes influence model selection, tuning, calibration or uncertainty thresholds.
- [ ] All model comparisons use documented, reproducible folds and preprocessing.
- [ ] Three-class internal metrics and appropriately scoped external metrics are reported, including per-class support and confidence intervals.
- [ ] Uncertainty methods are compared on error detection and risk–coverage, not merely the number of flagged cases.
- [ ] SHAP results include a precise target definition, stability analysis and appropriately qualified biological claims.
- [ ] Code, configs, environment and data provenance are sufficient to reproduce every main table and figure.

---

## Phase 1 — Audit and freeze the existing baseline (P0)

**Purpose:** Establish exactly what the current manuscript's numbers mean before changing code.

### Tasks
- [ ] Tag the current repository and archive the original manuscript, configs, environment and predictions as `baseline_v1`.
- [ ] Record dataset accessions, platform IDs, raw files, annotation versions, inclusion/exclusion rules and sample identifiers.
- [ ] Audit the order of probe mapping, gene aggregation, B-HOT+ filtering, ComBat, scaling, splitting, hyperparameter tuning, probability generation and SHAP.
- [ ] Confirm whether ComBat and robust scaling were fitted using pooled train/external samples, and whether CV preprocessing used held-out folds.
- [ ] Determine whether GSE98320 contains repeated biopsies per patient and whether usable patient/group identifiers are available.
- [ ] Check whether GSE129166 patients/samples overlap with any development source.
- [ ] Reproduce all seven-model metrics and the TabPFN default/tuned comparison from fixed seeds.
- [ ] Verify the original paper's external evaluation definitions before comparing metrics; do not compare different subsets or metrics as equivalent.
- [ ] Investigate any inconsistency between the manuscript's SHAP figure ranking and ambiguity-specific difference ranking (e.g., PLA1A versus SLAMF7).

**Deliverables:** `reports/baseline_audit.md`, `results/baseline_v1/`, `configs/baseline_v1.yaml`, dataset manifest.

**Exit gate:** Every headline number can be traced to a particular prediction file, sample set, label mapping and preprocessing configuration.

## Phase 2 — Rebuild a defensible data and evaluation pipeline (P0)

### 2.1 Data construction
- [ ] Download/verify GSE98320 and GSE129166 from original sources; record checksums and access dates.
- [ ] Map platform-specific probes to stable gene identifiers with versioned annotations; document ambiguous mappings and aggregation rules.
- [ ] Reconstruct B-HOT and B-HOT+ panels; record intended, recovered and missing genes, including the six added genes.
- [ ] Preserve NR, ABMR and TCMR labels; document how molecular archetype training labels differ from histological external labels.
- [ ] Explicitly exclude Mixed/Borderline only according to a preregistered rule; report their counts and the clinical scope this exclusion creates.
- [ ] Summarize class imbalance, patient counts, duplicate samples, missingness, and potential confounders.

### 2.2 Leakage-controlled cross-validation
- [ ] Use 10 outer and 3 inner folds, with all learned transformations fitted only within each relevant training fold.
- [ ] If patient IDs exist, use group-aware splits (and stratification where feasible) to avoid patient overlap; document trade-offs when grouping and stratification conflict.
- [ ] Run all seven models on identical outer folds and feature sets.
- [ ] Restrict hyperparameter selection, feature selection and any class reweighting to inner training folds.
- [ ] Save outer-fold class probabilities and true labels for unbiased internal comparisons.
- [ ] Define macro-F1 as the primary model-selection metric; accuracy, per-class recall/precision/F1 and balanced accuracy as secondary metrics.
- [ ] Pre-specify tie-break rules, seeds and search budgets; do not use external performance to choose the winner.

### 2.3 Cross-platform harmonization: design and sensitivity study

**Important:** Standard ComBat is not automatically a train-only transform that can be fitted on one platform and applied to an entirely unseen platform. Do not claim an inductive evaluation unless the chosen procedure genuinely supports unseen samples/platforms.

- [ ] Establish a clearly labeled **transductive reproduction** of the original pooled ComBat approach, where external expression covariates are used without labels. Do not describe this as fully independent preprocessing.
- [ ] Develop an **inductive/deployment-compatible** alternative, such as a validated reference-based harmonization strategy or per-sample/platform normalization supported by the assay and available reference data.
- [ ] If no defensible inductive harmonization is possible, make transductive generalization the explicit study setting and narrow claims accordingly.
- [ ] Fit scaling parameters only on training partitions wherever the method permits; document cohort-wise normalization when required by the platform.
- [ ] Compare approaches using PCA, batch separability diagnostics, class preservation and predictive performance, not PCA alone.
- [ ] Check for batch–diagnosis confounding and explain why apparent batch removal may not imply biological preservation.

**Deliverables:** `src/data/`, `src/preprocessing/`, `src/evaluation/splits.py`, `reports/harmonization_audit.md`, fold manifests.

**Exit gate:** A reviewer can identify exactly which data were available to each transformation and which generalization setting each result supports.

## Phase 3 — Train, select and evaluate models correctly (P0)

### Tasks
- [ ] Train LASSO logistic regression, ridge logistic regression, SVM, random forest, XGBoost, MLP and TabPFN with documented hyperparameters.
- [ ] Record software versions, TabPFN model/checkpoint/version, device and inference constraints.
- [ ] Select the final model using development-set CV only; refit on the full development cohort with the selected procedure.
- [ ] Lock model, preprocessing, calibration strategy and decision thresholds before opening external labels for final testing.
- [ ] Evaluate on the complete 77-sample external cohort and report the confusion matrix and all three classes **with their actual support**, without implying that two TCMR samples provide stable TCMR performance.
- [ ] Separately report the prespecified 75-sample NR/ABMR subset, clearly labeling it as a subset analysis.
- [ ] Report whether TCMR remained an allowed predicted class in subset analysis.
- [ ] Compute patient-level or sample-level bootstrap confidence intervals as appropriate; account for clustering when repeat biopsies exist.
- [ ] Compare paired predictions with suitable paired methods and uncertainty intervals; avoid declaring superiority based only on small numerical differences.
- [ ] Check whether the model selected by CV remains competitive externally without re-selecting it based on that test.

**Deliverables:** `results/models/`, `results/external_locked/`, `tables/model_comparison.csv`, `figures/confusion_matrices/`.

**Exit gate:** External test data were used for final evaluation, not model development, and the manuscript does not overclaim TCMR generalization.

## Phase 4 — Strengthen the TCMR and external generalization evidence (P0/P1)

- [ ] Search GEO and the literature for independent kidney-biopsy expression cohorts with NR, ABMR and sufficient TCMR representation.
- [ ] Screen candidate cohorts for biopsy tissue (not peripheral blood), compatible assay/platform, available expression matrices, trustworthy labels, sample counts, and patient overlap.
- [ ] Document eligibility decisions in `reports/external_dataset_screening.md`.
- [ ] Reserve each new cohort for a predefined role: development, calibration or locked external test; never switch roles after seeing results.
- [ ] If sufficient TCMR data exist, perform three-class external evaluation with confidence intervals and per-class metrics.
- [ ] If not, explicitly present TCMR as an internal-only or exploratory finding and narrow external claims to NR/ABMR.
- [ ] Report performance by cohort/platform and relevant clinical strata when metadata and sample sizes permit.

**Exit gate:** Claims match the actual externally validated populations and diagnostic categories.

## Phase 5 — Turn uncertainty into a measurable contribution (P1)

### Candidate uncertainty scores
- [ ] Prediction margin: `p_top1 - p_top2` (existing baseline).
- [ ] Predictive entropy: `-sum_k p_k log(p_k)`.
- [ ] Maximum-class probability: `1 - max_k p_k` as an uncertainty score.
- [ ] Optional: ensemble disagreement or a conformal prediction method with separate, exchangeable calibration data; state limitations under distribution shift.

### Calibration and evaluation
- [ ] Assess uncalibrated reliability using multiclass log loss, Brier score, reliability diagrams and ECE with stated binning.
- [ ] Fit any calibration model on development-only held-out/out-of-fold data without reusing the same outcomes for unbiased evaluation.
- [ ] Evaluate whether calibration improves probability quality and whether it affects uncertainty ranking.
- [ ] Measure error-detection AUROC and AUPRC (report error prevalence and the positive class definition).
- [ ] Plot risk–coverage curves and compute area under the risk–coverage curve (AURC).
- [ ] Report coverage, retained-sample accuracy/macro-F1 and error capture at prespecified review budgets (e.g., 5%, 10%, 20%).
- [ ] Compare margin thresholds including 0.15, but select operating thresholds only from development/calibration data.
- [ ] Evaluate uncertainty by predicted/true class and especially TCMR where counts permit.
- [ ] Do not call low-margin cases clinically ambiguous without independent clinical adjudication; use **model-ambiguous** or **low-confidence** instead.

**Deliverables:** `src/uncertainty/`, `results/uncertainty/`, `figures/risk_coverage.png`, `figures/reliability.png`, `tables/uncertainty_comparison.csv`.

**Exit gate:** TRACER shows whether uncertainty scores predict errors and what accuracy/coverage trade-off abstention creates.

## Phase 6 — Make SHAP analysis rigorous and class-specific (P1)

- [ ] Specify the exact explained output (class probability, logit, or predicted-minus-runner-up probability).
- [ ] Define the SHAP contrast mathematically. For example, for fixed class pair `(a,b)`, calculate `phi_g^(a) - phi_g^(b)` before taking absolute values; explain whether runner-up classes vary by sample.
- [ ] Compare ambiguous and non-ambiguous samples with the same class-pair composition or adjust for composition to avoid confounding.
- [ ] Reproduce the existing 30-point k-means background and test sensitivity to multiple background sizes and seeds.
- [ ] Repeat explanations across bootstrap samples / folds to assess top-gene ranking stability.
- [ ] Report uncertainty intervals for ambiguity-specific gene contribution differences; control false discovery where formal hypothesis tests are made.
- [ ] Separate ABMR–NR, TCMR–NR and ABMR–TCMR confusion pairs when sample counts support them.
- [ ] Compare genes highlighted by TabPFN SHAP with original B-HOT+ random forest feature rankings.
- [ ] Explain clearly why overall absolute SHAP ranking and the *difference* between ambiguous and non-ambiguous contributions need not agree.
- [ ] Avoid causal claims: SHAP measures contributions to model outputs, not proof that a gene causes clinical ambiguity.

**Deliverables:** `src/explainability/`, `results/shap/`, class-pair figures, stability table, revised SHAP methods subsection.

**Exit gate:** Gene-level findings are reproducible, their comparison groups are well defined, and biological claims do not exceed the evidence.

## Phase 7 — Biological interpretation and enrichment (P1)

- [ ] Define a principled gene-ranking/list construction procedure from stable SHAP results.
- [ ] Run pathway enrichment against Reactome and/or Gene Ontology using the **measured B-HOT+ gene universe** as the background when appropriate.
- [ ] Apply false-discovery-rate correction and report effect sizes, adjusted p-values and pathway gene membership.
- [ ] Investigate humoral/B-cell, plasma-cell, NK/cytotoxic and other immune-response pathways only where supported by the enrichment results.
- [ ] Compare enriched pathways between ambiguity class pairs, accounting for low sample counts.
- [ ] Discuss whether findings replicate known transplant-rejection biology versus providing a genuinely new observation.
- [ ] Distinguish model attribution, differential expression and biological causality; these are not interchangeable.

**Deliverables:** `results/pathways/`, `figures/pathway_enrichment.png`, `reports/biological_interpretation.md`.

**Exit gate:** The manuscript makes a precise, qualified biological claim backed by a transparent enrichment workflow.

## Phase 8 — Ablations, robustness and statistical checks (P1/P2)

| Ablation / sensitivity test | Question answered |
|---|---|
| B-HOT vs B-HOT+ | Do the six added genes help each classifier? |
| Default vs tuned TabPFN | Does additional tuning improve generalization? |
| Transductive vs inductive-compatible harmonization | How sensitive are claims to cross-platform processing? |
| Margin vs entropy vs max-probability | Which uncertainty score detects errors most effectively? |
| Calibrated vs uncalibrated probabilities | Does calibration improve reliability? |
| SHAP background size / seed | Are gene rankings stable? |
| Grouped vs ordinary CV, if feasible | Does repeated-patient structure affect estimates? |
| Three-class vs prespecified NR/ABMR subset | How does the evaluation population affect interpretation? |

- [ ] Use the same fixed splits and evaluation definitions within each comparison.
- [ ] Report uncertainty intervals and distinguish exploratory from confirmatory analyses.
- [ ] Do not repeatedly inspect locked external results while deciding which ablations to keep.

**Deliverables:** `results/ablations/`, `tables/ablation_results.csv`, `reports/robustness.md`.

## Phase 9 — Rewrite the manuscript for submission (P1)

### Recommended story

**Suggested positioning:** *Uncertainty-aware, explainable B-HOT+ transcriptomic classification of kidney transplant rejection under cross-cohort evaluation.*

The central contribution should be evidence about **when the classifier is uncertain, whether that uncertainty predicts mistakes, and which molecular patterns accompany difficult decisions**. A seven-model leaderboard is supporting evidence, not the main novelty claim.

### Required manuscript revisions
- [ ] Abstract: report cohort/sample counts, the precise externally evaluated classes, uncertainty performance and limitations.
- [ ] Introduction: articulate the unresolved question left by the 2022 B-HOT+ study.
- [ ] Related work: differentiate gene-panel optimization from classifier benchmarking and uncertainty analysis.
- [ ] Methods: include a complete preprocessing/split/harmonization diagram and explicit inductive/transductive distinction.
- [ ] Methods: provide hyperparameter grids, selection criteria, probability calibration and uncertainty-threshold procedures.
- [ ] Results: add confidence intervals, confusion matrices, per-class support, risk–coverage and calibration figures.
- [ ] Results: distinguish overall SHAP magnitude from ambiguity-specific differences.
- [ ] Discussion: distinguish association from biological causality and explain label differences between cohorts.
- [ ] Limitations: address cohort size, TCMR, repeated patients, platform shifts, sample selection and SHAP dependence on model/background.
- [ ] References: verify each citation and DOI; cite original B-HOT+ methods accurately.
- [ ] Availability: provide a public repository, reproducible environment, config files and instructions for obtaining GEO data.
- [ ] Follow the chosen venue's page limit, formatting, ethics and data/code policies.

### Minimum figures and tables

1. **Figure 1:** Data and evaluation workflow with leakage boundaries.
2. **Table 1:** Cohort, class, patient and platform characteristics.
3. **Table 2:** Nested-CV model comparison with confidence intervals.
4. **Table 3:** Locked external evaluation with per-class support and confusion matrix.
5. **Figure 2:** Risk–coverage and uncertainty error-detection comparisons.
6. **Figure 3:** Probability calibration / reliability diagrams.
7. **Figure 4:** Class-pair SHAP contributions and stability.
8. **Figure 5:** Pathway enrichment results (if statistically supported).
9. **Table 4:** Ablation and harmonization sensitivity study.

**Deliverables:** `paper/tracer_revised.tex`, `paper/references.bib`, `paper/figures/`, `paper/supplementary.pdf`.

## Phase 10 — Reproducibility and submission checklist (P1)

- [ ] One command/script reproduces dataset preparation from documented public sources.
- [ ] One command/script reproduces the fixed folds and model benchmark.
- [ ] All random seeds, library versions and compute hardware are documented.
- [ ] Tests verify no fit on test data, no sample overlap across grouped splits, and stable class-label mappings.
- [ ] No PHI or restricted patient metadata is committed to the repository.
- [ ] Figures/tables regenerate from saved prediction and analysis artifacts.
- [ ] Original baseline and revised results are clearly distinguished.
- [ ] All claims in the abstract are supported by results tables.
- [ ] At least one independent researcher reviews the experimental protocol and manuscript.
- [ ] Check current CFP and proceedings/indexing details on the official conference website before submission.

---

## Suggested repository structure

```text
TRACER/
├── README.md
├── plan.md
├── requirements.txt
├── configs/
│   ├── baseline_v1.yaml
│   ├── preprocessing.yaml
│   ├── models.yaml
│   ├── evaluation.yaml
│   └── uncertainty.yaml
├── data/
│   ├── README.md
│   └── manifests/
├── src/
│   ├── data/
│   ├── preprocessing/
│   ├── models/
│   ├── evaluation/
│   ├── uncertainty/
│   ├── explainability/
│   └── biology/
├── scripts/
│   ├── 01_audit_baseline.py
│   ├── 02_prepare_data.py
│   ├── 03_run_nested_cv.py
│   ├── 04_select_and_refit.py
│   ├── 05_external_evaluation.py
│   ├── 06_uncertainty_analysis.py
│   ├── 07_shap_analysis.py
│   ├── 08_pathway_analysis.py
│   └── 09_generate_figures.py
├── tests/
├── results/
│   ├── baseline_v1/
│   ├── models/
│   ├── external_locked/
│   ├── uncertainty/
│   ├── shap/
│   ├── pathways/
│   └── ablations/
├── figures/
├── tables/
├── reports/
└── paper/
```

Do not create every directory just for appearances; add modules as phases are implemented. Keep large raw GEO files and generated artifacts out of Git unless their licenses and sizes permit inclusion.

## Recommended execution order

| Order | Phase | Priority | Dependency |
|---|---|---|---|
| 1 | Audit baseline | P0 | None |
| 2 | Data, leakage and harmonization redesign | P0 | 1 |
| 3 | Correct model selection and evaluation | P0 | 2 |
| 4 | External/TCMR dataset expansion | P0/P1 | 2; can research in parallel |
| 5 | Calibration and uncertainty evaluation | P1 | 3 |
| 6 | SHAP stability and class-pair analysis | P1 | 3–5 |
| 7 | Pathway analysis | P1 | 6 |
| 8 | Ablations and robustness | P1/P2 | 3–7 |
| 9 | Paper revision | P1 | 3–8 |
| 10 | Reproducibility audit and submission | P1 | 9 |

### Minimum viable submission versus stronger journal version

**Minimum defensible submission:** Phases 1–3, honest treatment of Phase 4 limitations, core Phase 5 uncertainty metrics, basic Phase 6 stability, and Phases 9–10. Do not submit with unresolved leakage or external-test model selection.

**Stronger biomedical journal version:** Add an independent TCMR-capable cohort, full uncertainty/calibration comparison, class-pair SHAP stability, biological enrichment and robust sensitivity analyses.

## Immediate next actions

1. Freeze the existing repo and export sample-level predictions and fold assignments.
2. Trace exactly where ComBat and scaling are fitted and identify any repeated patients.
3. Write a one-page evaluation protocol specifying the development/test boundary, primary metric, and allowed harmonization setting.
4. Only then rerun the seven-model benchmark.

**Final principle:** A lower but unbiased score is more publishable than a higher score produced by an evaluation protocol that does not match the paper's claims.
