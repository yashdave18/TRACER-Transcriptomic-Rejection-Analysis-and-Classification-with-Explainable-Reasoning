# Proposed manuscript revision

Working title: **Uncertainty-aware B-HOT+ transcriptomic classification of kidney transplant rejection: a reproducibility and selective-prediction study**.

This is replacement research text based on available evidence, not a submission-ready manuscript. No original manuscript source was available locally. Numerical claims below refer to reanalysis of saved historical predictions unless explicitly identified otherwise.

## Research objective

We investigate whether prediction uncertainty identifies errors in B-HOT+ kidney-transplant biopsy classification and whether a review policy can reduce retained error while preserving diagnostic coverage. We additionally examine how the interpretation of low-confidence cases depends on attribution definitions, cross-cohort processing and the distinction between molecular and histological reference labels.

## Methods text

The local development matrix contains 1,181 biopsies labeled NR (774), ABMR (326) or TCMR (81), with 767 gene features. The historical external matrix contains 77 biopsies, including 60 NR, 15 ABMR and two TCMR cases. These matrices were previously processed using pooled cross-cohort ComBat. Current sensitivity experiments therefore estimate performance conditional on transductively processed expression and do not establish deployment-compatible harmonization.

A revised nested-CV implementation uses shared ten-fold outer and three-fold inner partitions, median imputation and scaling fitted within training partitions, and macro-F1 for tuning. Patient grouping is used when complete identifiers are available; those identifiers are absent from the current exports. All class probabilities and fold memberships are saved. The completed ridge sensitivity run is a feasibility demonstration of this protocol, not a full algorithm comparison.

We reanalyzed historical TabPFN probabilities using prediction-margin uncertainty, predictive entropy and one minus the maximum predicted probability. Incorrect predictions were the positive class for error-detection AUROC and average precision. Selective prediction was summarized by risk–coverage curves, their explicitly defined discrete area, and actual retained performance at maximum review budgets of 5%, 10% and 20%. Calibration diagnostics comprised multiclass log loss, summed Brier score and ten-bin top-label reliability. Descriptive percentile intervals resampled fixed predictions 2,000 times at the sample level because patient linkage was unavailable.

## Results text supported by current artifacts

Recalculation from the saved development predictions reproduced accuracy of 91.53% and macro-F1 of 87.86%. Margin uncertainty achieved error-detection AUROC 0.9164 at an error prevalence of 8.47%. The historical margin cutoff of 0.15 identified 49 low-confidence samples and captured 25 of 100 errors. Retained coverage was 95.85% and retained accuracy was 93.37%. Reviewing the most uncertain cases up to a 10% budget captured 54% of errors with 90.01% retained coverage and 95.67% retained accuracy. These operating points are retrospective descriptions, not independently validated deployment thresholds.

Historical gene summaries differed because they measured different quantities: PLA1A led overall attribution magnitude among low-confidence cases, whereas SLAMF7 led the difference between low-confidence and comparison-group magnitudes. The historical statistic sums the absolute attributions of the predicted and runner-up classes; it is not the attribution contrast between their probabilities. A new fixed-class-pair analysis and stability study are required before drawing stronger biological conclusions.

## Discussion and limitations text

The findings motivate evaluating uncertainty as error triage rather than treating every flagged sample as clinically ambiguous. Unflagged errors remain substantial at the historical cutoff, and higher retained accuracy must be interpreted jointly with reduced coverage and changing class composition. Small numerical differences among uncertainty measures do not establish superiority.

The historical external cohort influenced earlier model selection and cannot now serve as an untouched confirmatory test. Its two TCMR observations cannot establish reliable TCMR generalization. Pooled preprocessing, unresolved patient clustering, differences in label provenance, incomplete historical software provenance and post hoc threshold exploration constrain interpretation. Attribution associations are not evidence of biological causation, and pathway or biomarker claims await stability and enrichment analyses.

## Items required before writing a final abstract

Provide the completed same-fold model table, independently scoped external results with support and intervals, frozen review-policy results, class-pair SHAP stability and any supported enrichment. Do not insert historical external accuracy as a new independent-validation result. The actual artifact definitions and open gates are in [the protocol](../reports/evaluation_protocol.md) and [implementation status](../reports/implementation_status.md).
