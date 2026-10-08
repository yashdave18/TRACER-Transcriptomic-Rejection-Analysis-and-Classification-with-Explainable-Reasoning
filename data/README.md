# Data provenance

The committed `GSE98320.csv` and `GSE129166.csv` are **historical processed matrices**, not raw expression suitable for claiming fold-independent harmonization. Keep them unchanged. Their SHA-256 checksums and audited cohort counts are in [the manifest](manifests/datasets.json).

Each matrix has `sample_id`, `diagnosis` and 767 numeric gene-ID columns. Labels are NR, ABMR or TCMR. There are no patient IDs in these exports. Do not assume that each GSM accession is an independent patient. If patient IDs are recovered, add them to a new versioned matrix with a complete `patient_id` column; the new splitter will use them at both CV levels.

The original annotation files, raw GEO files, exclusion log and B-HOT+ mapping are not present locally. Local checksums certify the files audited here; they do not establish raw-source integrity or reproduce probe mapping. Raw files belong in ignored `data/raw/` and require their own access dates, checksums, annotation version and inclusion log.

`tabpfn_uncertainty_results.csv` contains historical development probabilities, aligns with 1,181 development rows, and lacks original fold assignments. Its `Ambiguous` flag means model-low-confidence. The new analysis recomputes predictions and uncertainty from explicitly ordered probability columns rather than trusting saved correctness/flag columns.

New prediction schema: `sample_id,y_true,y_pred,P_ABMR,P_NR,P_TCMR`, with optional `outer_fold` and `patient_id`. Preserve all three probability columns in a two-class population subset. Patient metadata must be public/deidentified and appropriate for repository use.
