# AF-DrugTarget-MR-RCT-Triangulation

Reproducibility package for:

> Luo Q, Liu M, Song Y, Zheng X, Shi Y. **Triangulating genetic and randomised evidence for atrial fibrillation prevention: a systematic review and meta-analysis.** *European Heart Journal*. [DOI to be added on acceptance]

- **Registration:** PROSPERO CRD420261613099 (registered retrospectively; record published 12 December 2026)
- **Package version:** v3.5 (15 December 2026)
- **Current changes (v3.3):** a pooling guard refuses to combine estimates that differ in effect type (HR/RR/OR), outcome definition, time window or exposure unit and lists them in v33_results.json (not_pooled). Consequences: ODYSSEY OUTCOMES HR is listed separately from the Tier 3 PCSK9 SAE count pool (six trials, RR 0.92, 0.76-1.10); the recurrent SGLT2i pool is removed (DARE-AF HR and Lian 2025 RR reported singly); the COP-AF pilot adjusted HR is listed separately from the colchicine POAF pool (eight trials, RR 0.68, 0.55-0.83); SGLT2 MR estimates are reported separately (HbA1c SD units not verifiably identical; pools are sensitivity only); the TSH primary MR estimate is Larsson 2019 alone (1.15, 1.11-1.19); strict MR pools require full-text verification, resolved AF-GWAS cohorts and one exposure unit; MR-182 (Dalila 2023) full text confirmed as a one-sample HR. prisma_counts_v30.json was removed because it no longer matched the current flow counts (current counts: Supplementary Methods S1.12 and Figure 1).
- **Current changes (v3.4):** no pooled MR value is computed where the effect types differ (TSH: no pooled value of any kind is computed; Larsson 2019, 1.15, 1.11-1.19, is the primary estimate and the other studies are listed individually) or the exposure unit is unresolved (SGLT2: the three HbA1c-scaled studies are listed singly); the colchicine POAF pool is documented as seven arm-count recomputations plus one published RR, with a seven-trial sensitivity analysis (RR 0.76, 0.65-0.88; key SEC_sens_countsOnly:POAF:Colchicine). Pinned values: 131 keys and 47 estimator analyses. File names keep the v33 label.
- **Current changes (v3.5):** ODYSSEY OUTCOMES HR rows: participant number left blank and labelled "analysis denominator / baseline-AF exclusion of this HR not confirmed"; the HR is a standalone supportive estimate (analysis PCSK9i_ODYSSEY_HR), not pooled. Liang 2026 endpoint recorded as the composite AF/AFL/AT >= 30 s; it remains unpooled because its design could not be confirmed as randomised. robustness_matrix_v33.csv has a new column RCT_indication_strata_as_published; re-pooled Raveendra strata are marked "[re-pooled strata, exploratory]". The pooling guard checks effect type, AF data type, time window and analysis role for trials and exposure unit and measure for MR; outcome definitions are not classified by the code and were checked manually; built-in counter-example tests are run at start-up; the mixed-measure switch was removed. Pinned values: 130 keys (the duplicate key RCT:PCSK9i_primary was removed; no value changed) and 47 estimator analyses. New files: fan2025_target_mapping_v35.csv and fan2025_instrument_positions_v35.csv (prespecified mapping of Fan 2025 proteins to targets; cis rule +/-1 Mb of the gene), new_records_reconciliation_v35.csv (record-by-record disposition of the 76 newly identified records) and search_audit/ (search and screening logs). File names keep the v33 label.
- **Repository:** https://github.com/shiyongfeng-R/AF-DrugTarget-MR-RCT-Triangulation
- **Corresponding author:** Yongfeng Shi, Department of Cardiology, The Second Hospital of Jilin University

## What this package does

`run_meta_analysis.py` recomputes the meta-analyses reported in the manuscript from the packaged input files:

- random-effects pooling with restricted maximum-likelihood (REML) estimation of between-study variance;
- modified Hartung–Knapp confidence intervals and DerSimonian–Laird sensitivity estimates;
- the AF-GWAS underlying-cohort overlap guard and selection of strictly cohort-independent MR estimates;
- the PCSK9 exposure-unit sensitivity analysis and the SNP-level IVW recomputation of Li 2024 (MR-104);
- postoperative and recurrent AF secondary-strata pools;
- the inference and evidence robustness matrix.

All file paths are resolved relative to the folder containing the script, so the package runs from any location.

## Contents

| File | Role |
|---|---|
| `run_meta_analysis.py` | Analysis script |
| `trial_level_inputs.csv` | Trial and stratum-level inputs (77 rows; rows are trials or indication strata, not 77 distinct trials) |
| `expected_manuscript_values_v33.csv` | Pinned pooled values (130 keys, including the leave-one-stratum-out and most-precise-stratum sensitivity estimates for the Raveendra strata), asserted by run_meta_analysis.py |
| `expected_estimator_values_v33.csv` | Pinned DL/PM/REML +/- HK values (47 analyses) |
| `expected_manuscript_values_v33_li2024_published.csv`, `expected_estimator_values_v33_li2024_published.csv` | Pinned values for `--li2024-se=published` |
| `li2024_snp_level_recomputation.csv` | Li 2024 (MR-104) instrument-level data: Li 2024 Table 2 vs GLGC 2013 exposure, Nielsen 2018 AF outcome (21 SNPs; input) |
| `mr_study_level_inputs.csv` | MR study-level estimates (69 rows) |
| `af_gwas_case_counts.json` | AF-GWAS case counts and cohort mapping (required input) |
| `abstract_only_status.json` | Full-text / abstract-only status of MR studies (required input) |
| `secondary_strata_pools_v33.csv` | Output: postoperative and recurrent AF pools (regenerated on each run) |
| `pcsk9_unit_sensitivity_v33.csv` | Output: PCSK9 exposure-unit sensitivity analysis (regenerated on each run) |
| `li2024_published_vs_recomputed_v33.csv` | Output: Li 2024 published vs recomputed log-OR, SE and CI (regenerated on each run) |
| `estimator_sensitivity_v33.csv` | Output: estimator sensitivity table (regenerated on each run) |
| `af_gwas_cohort_overlap_matrix.csv` | Output: AF-GWAS underlying-cohort overlap matrix (regenerated on each run) |
| `robustness_matrix_v33.csv` | Output: robustness matrix across inference choices (regenerated on each run) |
| `v33_results.json` | Output: all computed estimates and strict-selection decisions (regenerated on each run) |
| `verification_output_v33.txt` | Captured console output of a verified standalone run |
| `mr_quality_assessment_matrix.csv` | MR quality assessment matrix (reference) |
| `fan2025_target_mapping_v35.csv` | Prespecified mapping of Fan 2025 proteins to the drug targets of this review; present/absent status (reference) |
| `fan2025_instrument_positions_v35.csv` | Instrument positions of the mapped Fan 2025 proteins relative to the gene (cis rule +/-1 Mb) (reference) |
| `new_records_reconciliation_v35.csv` | Disposition of the 76 newly identified records, with Van Mieghem 1996 listed separately outside the 76 (reference) |
| `search_audit/` | Search exports, de-duplication and screening logs, CENTRAL update screening, Scopus re-screen worksheet (re-screen columns pending) and supplementary search logs (reference) |
| `requirements.txt` | Exact package versions used |
| `LICENSE` | MIT License |

## Requirements

- Python 3.13.5
- numpy 2.5.5
- scipy 1.18.1
- pandas 3.0.6

Install the dependencies with:

```
pip install -r requirements.txt
```

## Run

```
python3 run_meta_analysis.py
```

Options: `--li2024-se=published` makes the SEs derived from the published Li 2024 CIs primary (the recomputed SEs become the sensitivity analysis; pinned separately); `--unit-rule=exclude` drops MR-104 from the strict pools (unpinned; outputs written with a suffix).

## Expected output

- Exit code 0.
- `Regression checks vs v2.9 values: 9/9 PASS`
- `Pinned expected values (expected_manuscript_values_v33.csv): 130/130 PASS`
- `All v3.0-v3.3 assertions passed.`
- The console output matches `verification_output_v33.txt`, and the regenerated output files listed above are rewritten in this folder.

Verified on 15 December 2026 from a fresh copy of this folder.

## Scope

This package documents computational reproducibility from the packaged input files. It is distinct from the primary-source data-extraction audit. Independent dual-reviewer verification of the inputs and of the RoB 2 judgements was pending at the time of submission.

## Licence

Code is released under the MIT License (see `LICENSE`). The input data were extracted from published articles and ClinicalTrials.gov records, which remain the property of their respective sources; please cite the original sources when reusing them.
## v3.1 (14 Dec 2026, Samoa UTC+13)
- MR-S00134 (Chen 2024) uses urinary sodium (GCST90013989), not HbA1c: removed from the SGLT2 HbA1c set and listed separately; SGLT2 studies are reported singly (no pooled value from v3.4).
- Liang 2026 moved out of the recurrent-AF colchicine pool (design not confirmable as RCT): pool = Deftereos 0.63 (0.44-0.89); sensitivity incl. Liang 0.51 (0.28-0.91).
- New section 7: DL / PM / REML, each +/- modified HK, for all 40 pooled analyses (estimator_sensitivity_v31.csv, pinned in expected_estimator_values_v31.csv).
- Output files renamed *_v31. Run: python3 run_meta_analysis.py (exit 0: 9/9 regression, 111/111 pinned, 40x6 estimator values).

## Version history

- **Update v3.2 (15 December 2026):** AF-GWAS labels of MR-045, MR-077, MR-099 and MR-109 corrected from the full texts, giving a cohort-disjoint SGLT2 pair (not pooled from v3.4); the two genome-wide SBP estimates are no longer pooled; the LDL-C unit of Li 2024 (MR-104), not stated in the paper, was verified as per 1 SD against the GLGC 2013 source summary statistics (all 21 PCSK9/HMGCR instruments match by rsID, allele, beta and SE), and its SEs are recomputed by SNP-level IVW (GLGC 2013 x Nielsen 2018, GCST006414) because the published CIs are symmetric on the OR scale. Strict PCSK9 MR 0.80 (0.60-1.07), I2 90%, HK 0.12-5.31; strict HMGCR MR 1.11 (1.01-1.23), I2 0%, HK 0.58-2.11; with the published-CI SEs (sensitivity) 0.80 (0.59-1.07) and 1.11 (1.01-1.22). The robustness matrix (robustness_matrix_v32.csv) reports the strict TSH pool, 1.17 (1.08-1.27), in column a_REML_MR; the three-study pool 1.15 (1.11-1.18) was kept as a labelled sensitivity in v3.2 and is not computed from v3.4.
- **Update (14 December 2026, third commit):** records found by the supplementary full-text search without a mandatory AF term are not part of any input file. SUPPORT (olmesartan in hypertensive heart failure; new-onset AF 21/578 vs 31/568) is cited narratively in the Supplement because no analysis stratum matches its population, and Amar 2015 (perioperative atorvastatin before lung resection) was excluded after full-text review (subgroup-only data, trial stopped early, possible overlap with Amar 2000). All computed values are unchanged; the script output equals verification_output_v31.txt.
- **Update (14 December 2026, second commit):** pinned expected values added (110/110 asserted); Supplementary Table S5 colchicine POAF rows updated to k = 9 after reproducing the k = 8 values with the same code.
- **Update (14 December 2026):** Khuri 1987 (oral nadolol vs placebo after CABG) added to the postoperative-AF beta-blocker stratum (AF/flutter 8/67 vs 16/74, derived from reported percentages); beta-blocker POAF pool 0.51 (0.32-0.80), k = 5 -> 0.52 (0.36-0.77), k = 6. The script asserts both values.

## Source data for the Li 2024 (MR-104) recomputation

| Source | Version / file | Location | Download command | SHA-256 | Licence |
|---|---|---|---|---|---|
| GLGC 2013, joint analysis of Metabochip and GWAS, LDL cholesterol (Willer et al., Nat Genet 2013) | jointGwasMc_LDL.txt.gz | https://csg.sph.umich.edu/willer/public/lipids2013/ | curl -L -O https://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_LDL.txt.gz | ddf75ed591ffcce8c3e81ae2f4c77f4428cd7dbf4628b24467aa8cf6e85e3dce | No separate licence stated on the download page; reuse follows the terms of the source |
| Nielsen 2018 atrial fibrillation GWAS | GWAS Catalog GCST006414, nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl.gz | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006414/ | curl -L -O https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006414/nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl.gz | 87d8c0d8f52f62bb6e0c9f9ebb575c8275a5dabf27ec1b0303438b24eee3f359 | EMBL-EBI terms of use, https://www.ebi.ac.uk/about/terms-of-use/ |

This package contains the extracted instrument rows (li2024_snp_level_recomputation.csv), not the full source files. Running the script verifies the computations from the packaged inputs; it is not a full reproduction from the raw summary statistics.
