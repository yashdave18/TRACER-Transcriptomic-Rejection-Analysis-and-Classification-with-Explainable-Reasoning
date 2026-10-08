# Harmonization audit and next experiment

The existing exports support a retrospective transductive sensitivity analysis. Their upstream ComBat fit included both cohorts' expression, and preprocessing preceded CV. Moving a scaler into a Python pipeline fixes its own fit boundary but cannot remove upstream exposure.

| Processing setting | Expression available during fit | Permitted interpretation | Status |
|---|---|---|---|
| Historical pooled ComBat | Development plus external cohort; CV held-out expression also already processed | Historical transductive reproduction/sensitivity | Available, with unresolved R scaling and feature-count inconsistencies |
| Fold-specific reference strategy | Inner/outer training only; held-out samples transformed with fixed reference parameters | Inductive only if the method actually supports unseen samples/platforms | Not implemented or validated |
| Per-sample assay-supported normalization | Current sample plus a fixed reference; no new-cohort fitted parameters | Candidate deployment-compatible procedure | Must establish platform compatibility before implementation |

Do not call ordinary ComBat a generic `fit(train).transform(unseen_platform)` transformer. Reconstruct data before ComBat, pin probe mapping and gene aggregation, and compare defensible procedures on the same splits. Report PCA, batch-class confounding, batch predictability and preservation of rejection-related signals together. Improved visual mixing alone does not establish successful harmonization.

Before rerunning raw preparation, verify orientation using a tiny gene-by-sample matrix, reconcile the `robustscale` implementations, explicitly choose and record the intended centering/scaling definition, and replace conflicting hardcoded feature counts with a versioned panel manifest listing recovered/missing/duplicate identifiers. These changes must create a new data version; never overwrite historical exports.

The [baseline audit](baseline_audit.md) records the exact source evidence. Original raw files, annotation files and panel mapping are absent locally. The original script downloads/clones resources dynamically and expects annotation uploads. Consequently a verified raw reconstruction cannot be claimed from the current workspace alone.
