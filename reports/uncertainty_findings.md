# Historical uncertainty reanalysis

This analysis recomputes metrics from the existing 1,181-row TabPFN probability export. It is **not a retrained or independently validated model**. [Machine-readable results](../results/uncertainty/historical_v2/metrics.json), [score comparison](../results/uncertainty/historical_v2/uncertainty_comparison.csv), [review budgets](../results/uncertainty/historical_v2/review_budgets.csv).

| Score (higher = more uncertain) | Error AUROC | Error average precision | AURC |
|---|---:|---:|---:|
| 1 − prediction margin | 0.9164 | 0.4241 | 0.01129 |
| Predictive entropy | 0.9117 | 0.4450 | 0.01173 |
| 1 − maximum probability | 0.9173 | 0.4591 | 0.01123 |

Errors are the positive class, with prevalence 100/1,181 = 8.47%. Average precision is reported explicitly, not a trapezoidal PR-area estimate. Small differences between scores are descriptive; paired uncertainty intervals and tests have not established a winner.

At the historical margin threshold 0.15, 49 samples are flagged, including 25 errors. Retained coverage is 95.85%, retained accuracy 93.37%, and error capture 25%. This leaves 75 misclassifications among retained cases. The threshold was historically explored using the same development outcomes, so this does not validate a locked review policy.

| Maximum review budget, margin ranking | Reviewed | Retained coverage | Retained accuracy | Retained macro-F1 | Errors captured |
|---|---:|---:|---:|---:|---:|
| 5% | 59 | 95.00% | 93.67% | 90.66% | 29% |
| 10% | 118 | 90.01% | 95.67% | 93.84% | 54% |
| 20% | 236 | 80.02% | 98.10% | 97.69% | 82% |

These budgets rank this cohort's predictions. They are not fixed cutoffs transferable to another cohort. Retained macro-F1 also changes with class composition; inspect per-class support before interpreting selective performance.

Uncalibrated log loss is 0.2001, multiclass summed Brier score 0.1192, and ten-bin top-label ECE 0.01339. ECE alone is not a calibration guarantee. Reliability-bin counts are exported alongside the figure.

Accuracy is 91.53%, with exploratory sample-bootstrap 95% interval 89.92–92.97%; macro-F1 is 87.86%, interval 85.02–90.28%. The 2,000 bootstrap draws resample fixed predictions, not model fits. Missing patient IDs, overlapping CV training sets, historical selection and pooled preprocessing limit their interpretation.

![Historical risk–coverage](../results/uncertainty/historical_v2/risk_coverage.png)

![Historical reliability](../results/uncertainty/historical_v2/reliability.png)

Next, reproduce these diagnostics from revised OOF predictions and validate frozen thresholds on independent outcomes. Calibration training, paired method comparisons, class-specific uncertainty intervals and external uncertainty evaluation remain pending.
