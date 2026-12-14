# AF-DrugTarget-MR-RCT-Triangulation

Reproducibility package for:

> Luo Q, Liu M, Song Y, Zheng X, Shi Y. **Triangulating genetic and randomised evidence for atrial fibrillation prevention: a systematic review and meta-analysis.** *European Heart Journal*. [DOI to be added on acceptance]

- **Registration:** PROSPERO CRD420261613099 (registered retrospectively; record published 12 December 2026)
- **Package version:** v3.0 (14 December 2026)
- **Repository:** https://github.com/shiyongfeng-R/AF-DrugTarget-MR-RCT-Triangulation
- **Update (14 December 2026, third commit):** records found by the supplementary full-text search without a mandatory AF term are not part of any input file. SUPPORT (olmesartan in hypertensive heart failure; new-onset AF 21/578 vs 31/568) is cited narratively in the Supplement because no analysis stratum matches its population, and Amar 2015 (perioperative atorvastatin before lung resection) was excluded after full-text review (subgroup-only data, trial stopped early, possible overlap with Amar 2000). All computed values are unchanged; the script output equals verification_output_v31.txt.
- **Update (14 December 2026, second commit):** pinned expected values added (110/110 asserted); Supplementary Table S5 colchicine POAF rows updated to k = 9 after reproducing the k = 8 values with the same code.
- **Update (14 December 2026):** Khuri 1987 (oral nadolol vs placebo after CABG) added to the postoperative-AF beta-blocker stratum (AF/flutter 8/67 vs 16/74, derived from reported percentages); beta-blocker POAF pool 0.51 (0.32-0.80), k = 5 -> 0.52 (0.36-0.77), k = 6. The script asserts both values.
- **Corresponding author:** Yongfeng Shi, Department of Cardiology, The Second Hospital of Jilin University

## What this package does

`run_meta_analysis.py` recomputes the meta-analyses reported in the manuscript from the packaged input files:

- random-effects pooling with restricted maximum-likelihood (REML) estimation of between-study variance;
- modified Hartung–Knapp confidence intervals and DerSimonian–Laird sensitivity estimates;
- the AF-GWAS underlying-cohort overlap guard and selection of strictly cohort-independent MR estimates;
- the PCSK9 exposure-unit sensitivity analysis;
- postoperative and recurrent AF secondary-strata pools;
- the inference and evidence robustness matrix.

All file paths are resolved relative to the folder containing the script, so the package runs from any location.

## Contents

| File | Role |
|---|---|
| `run_meta_analysis.py` | Analysis script |
| `trial_level_inputs.csv` | Trial and stratum-level inputs (77 rows) |
| `expected_manuscript_values_v31.csv` | Pinned v3.0 pooled values (110 keys), asserted by run_meta_analysis.py |
| `mr_study_level_inputs.csv` | MR study-level estimates (69 rows) |
| `af_gwas_case_counts.json` | AF-GWAS case counts and cohort mapping (required input) |
| `abstract_only_status.json` | Full-text / abstract-only status of MR studies (required input) |
| `secondary_strata_pools_v31.csv` | Output: postoperative and recurrent AF pools (regenerated on each run) |
| `pcsk9_unit_sensitivity_v31.csv` | Output: PCSK9 exposure-unit sensitivity analysis (regenerated on each run) |
| `af_gwas_cohort_overlap_matrix.csv` | Output: AF-GWAS underlying-cohort overlap matrix (regenerated on each run) |
| `robustness_matrix_v31.csv` | Output: robustness matrix across inference choices (regenerated on each run) |
| `v31_results.json` | Output: all computed estimates and strict-selection decisions (regenerated on each run) |
| `verification_output_v31.txt` | Captured console output of a verified standalone run |
| `prisma_counts_v30.json` | PRISMA flow counts, including the Scopus audit (reference) |
| `mr_quality_assessment_matrix.csv` | MR quality assessment matrix (reference) |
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

## Expected output

- Exit code 0.
- `Regression checks vs v2.9 values: 9/9 PASS`
- `All v3.0 assertions passed.`
- The console output matches `verification_output_v31.txt`, and the regenerated output files listed above are rewritten in this folder.

Verified on 14 December 2026 from a fresh copy of this folder.

## Scope

This package documents computational reproducibility from the packaged input files. It is distinct from the primary-source data-extraction audit. Independent dual-reviewer verification of the inputs and of the RoB 2 judgements was pending at the time of submission.

## Licence

Code is released under the MIT License (see `LICENSE`). The input data were extracted from published articles and ClinicalTrials.gov records, which remain the property of their respective sources; please cite the original sources when reusing them.
## v3.1 (14 Dec 2026, Samoa UTC+13)
- MR-S00134 (Chen 2024) uses urinary sodium (GCST90013989), not HbA1c: removed from the SGLT2 HbA1c pool (now k=3: 0.65, 0.37-1.14; was k=4: 0.67, 0.42-1.07) and listed separately.
- Liang 2026 moved out of the recurrent-AF colchicine pool (design not confirmable as RCT): pool = Deftereos 0.63 (0.44-0.89); sensitivity incl. Liang 0.51 (0.28-0.91).
- New section 7: DL / PM / REML, each +/- modified HK, for all 40 pooled analyses (estimator_sensitivity_v31.csv, pinned in expected_estimator_values_v31.csv).
- Output files renamed *_v31. Run: python3 run_meta_analysis.py (exit 0: 9/9 regression, 111/111 pinned, 40x6 estimator values).
