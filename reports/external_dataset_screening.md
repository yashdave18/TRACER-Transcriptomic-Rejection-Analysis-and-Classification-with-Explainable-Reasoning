# Preliminary external-cohort screening

Screened 8 October 2026. This is source-based triage, not a completed eligibility or overlap audit. No candidate has been downloaded, evaluated or assigned a final experimental role.

| Cohort | Source-supported characteristics | Provisional decision and unresolved checks |
|---|---|---|
| GSE129166 | Existing local cohort: 77 filtered samples, including 2 TCMR | Historical external reanalysis only; already used in prior model selection. Insufficient basis for stable external TCMR claims |
| GSE48581 | GEO describes 300 kidney transplant biopsies plus 6 nephrectomies, GPL570 arrays and available processed data | Priority candidate. Exclude nephrectomies; verify complete NR/ABMR/TCMR mapping, patient IDs, overlap with development cohorts and compatibility of measured genes before reserving an external role |
| GSE36059 | Identified with GSE48581 in a primary research analysis of kidney-biopsy rejection transcriptomes | Candidate for metadata review. Direct GEO retrieval was unsuccessful in this session; do not assign counts, platform eligibility or independent status from recollection |

The GSE48581 record distinguishes 306 total deposited samples from 300 transplant biopsies; treating all records as eligible biopsies would be incorrect. [GEO GSE48581](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48581).

GSE36059 and GSE48581 were used together in a published analysis containing NR, AMR and TCMR biopsies. That provides a reason to screen them, not proof of independence from TRACER development data. [Primary research article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12259268/).

The development GEO record describes 1,208 biopsies and multiple molecular/histological annotations, whereas the local filtered molecular-label export has 1,181 rows. Reconstruct the exclusion log and do not substitute histological class counts for the current molecular-label counts. [GEO GSE98320](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98320).

For each candidate, record patient/biopsy identifiers, collection centers and dates, overlapping publications, raw/processed filenames and checksums, annotation version, label derivation, mixed/borderline exclusions and retained support by class. Distinct GEO accessions or disjoint GSM IDs do not establish independent patients. Freeze the candidate's role only after eligibility/overlap review and before any performance evaluation. If no independent TCMR cohort qualifies, retain an explicitly exploratory TCMR conclusion.
