# AbParatope Step 9 — stratified comparative evaluation

## Scope and safeguards

- Target: `contact_5_0A`.
- Official test set: 272,934 residue rows across 1,307 complexes.
- Step 7 threshold selected on validation: `0.760`.
- Step 8 threshold selected on validation: `0.765`.
- No retraining, threshold tuning, or model selection was performed on the test set.
- Heavy/light roles were assigned using the Step 4 complex manifest; IMGT regions came from the Step 6 test table.
- Confidence intervals resample complexes, not individual residues, to account for within-complex dependence.
- AP and ROC-AUC group tied scores at each threshold; global values are checked against the saved official metrics.

## Overall test-set comparison

| Metric | Step 7 | Step 8 | Difference (Step 8 − Step 7) |
|---|---:|---:|---:|
| PR-AUC | 0.57629 | 0.60270 | +0.02641 |
| ROC-AUC | 0.93511 | 0.94151 | +0.00640 |
| MCC | 0.56366 | 0.59734 | +0.03368 |
| F1 | 0.60665 | 0.63451 | +0.02787 |
| Recall | 0.76457 | 0.80517 | +0.04060 |
| Precision | 0.50279 | 0.52355 | +0.02076 |
| Brier score | 0.10941 | 0.10128 | -0.00813 |
| Log loss | 0.34190 | 0.31666 | -0.02524 |

## Heavy/light and IMGT-region performance

Micro-averaged residue-level metrics within each group. Each model uses its own validation-selected threshold for threshold-dependent metrics.

| Group | Residues | Positives | Step 7 AP | Step 8 AP | Δ AP | Step 7 MCC | Step 8 MCC | Δ MCC | Δ Recall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| chain:heavy | 160,123 | 21,293 | 0.5980 | 0.6196 | +0.0216 | 0.5746 | 0.6114 | +0.0368 | +0.0489 |
| chain:light | 112,811 | 8,266 | 0.5133 | 0.5484 | +0.0351 | 0.5216 | 0.5475 | +0.0259 | +0.0191 |
| region:CDR1 | 18,943 | 6,034 | 0.5414 | 0.5967 | +0.0553 | 0.2268 | 0.4377 | +0.2108 | +0.0777 |
| region:CDR2 | 13,465 | 4,793 | 0.5842 | 0.5892 | +0.0050 | 0.3495 | 0.3014 | -0.0481 | +0.0108 |
| region:CDR3 | 31,509 | 13,699 | 0.6354 | 0.6494 | +0.0141 | 0.3972 | 0.4243 | +0.0270 | -0.0200 |
| region:FR1 | 58,081 | 169 | 0.0351 | 0.0459 | +0.0108 | 0.0217 | 0.0090 | -0.0128 | -0.0296 |
| region:FR2 | 39,798 | 1,996 | 0.4291 | 0.4409 | +0.0118 | 0.3864 | 0.4564 | +0.0700 | +0.2620 |
| region:FR3 | 86,870 | 2,771 | 0.4038 | 0.4153 | +0.0115 | 0.4071 | 0.4452 | +0.0380 | +0.1469 |
| region:FR4 | 24,268 | 97 | 0.0419 | 0.1095 | +0.0676 | 0.0334 | 0.2325 | +0.1991 | +0.2887 |
| heavy:CDR1 | 10,810 | 3,655 | 0.5703 | 0.5936 | +0.0233 | 0.2130 | 0.4715 | +0.2585 | +0.0717 |
| heavy:CDR2 | 10,301 | 4,068 | 0.5954 | 0.6127 | +0.0173 | 0.2756 | 0.2331 | -0.0424 | +0.0423 |
| heavy:CDR3 | 21,607 | 10,409 | 0.6455 | 0.6558 | +0.0103 | 0.3558 | 0.4013 | +0.0455 | -0.0093 |
| heavy:FR1 | 32,082 | 115 | 0.0402 | 0.0563 | +0.0161 | 0.0252 | 0.0105 | -0.0147 | -0.0435 |
| heavy:FR2 | 22,220 | 1,339 | 0.4548 | 0.4817 | +0.0269 | 0.4221 | 0.4728 | +0.0507 | +0.3323 |
| heavy:FR3 | 49,639 | 1,634 | 0.4900 | 0.4889 | -0.0010 | 0.4839 | 0.4936 | +0.0097 | +0.1450 |
| heavy:FR4 | 13,464 | 73 | 0.0529 | 0.1443 | +0.0914 | 0.0372 | 0.2668 | +0.2296 | +0.3836 |
| light:CDR1 | 8,133 | 2,379 | 0.5016 | 0.5970 | +0.0955 | 0.2357 | 0.3883 | +0.1526 | +0.0870 |
| light:CDR2 | 3,164 | 725 | 0.5020 | 0.4448 | -0.0572 | 0.5282 | 0.4069 | -0.1213 | -0.1655 |
| light:CDR3 | 9,902 | 3,290 | 0.6027 | 0.6303 | +0.0276 | 0.4422 | 0.4317 | -0.0105 | -0.0538 |
| light:FR1 | 25,999 | 54 | 0.0261 | 0.0259 | -0.0002 | 0.0000 | -0.0003 | -0.0003 | +0.0000 |
| light:FR2 | 17,578 | 657 | 0.4350 | 0.3316 | -0.1034 | 0.3601 | 0.4159 | +0.0559 | +0.1187 |
| light:FR3 | 37,231 | 1,137 | 0.3014 | 0.2842 | -0.0171 | 0.2688 | 0.3655 | +0.0967 | +0.1495 |
| light:FR4 | 10,804 | 24 | 0.0055 | 0.0020 | -0.0035 | 0.0000 | 0.0000 | +0.0000 | +0.0000 |

## Paired complex-level bootstrap

These intervals describe the mean per-complex change, not the global micro-averaged PR-AUC change.

| Measure | Complexes | Mean delta | Median delta | 95% bootstrap CI |
|---|---:|---:|---:|---:|
| paired per-complex average-precision delta (Step8 - Step7) | 1,306 | +0.02610 | +0.01500 | [+0.02212, +0.03009] |
| paired per-complex MCC delta (Step8 - Step7) | 1,307 | +0.02834 | +0.04035 | [+0.02451, +0.03220] |
| paired per-complex recall delta (Step8 - Step7) | 1,307 | +0.03920 | +0.05000 | [+0.03386, +0.04486] |

## Interpretation cautions

- Subgroup PR-AUC values depend on each subgroup's positive prevalence; compare Step 7 and Step 8 within the same subgroup.
- Small subgroup counts, especially chain-by-region intersections, can produce unstable estimates.
- The complex bootstrap estimates uncertainty over sampled test complexes; it is not a substitute for an independent external test cohort.
- A positive delta indicates a larger metric for Step 8. For Brier score and log loss, a negative delta is an improvement.

## Audit checks

- Passed: 53/53 checks.
- All prediction keys and labels were required to match the Step 6 source before subgroup metrics were computed.

## Output files

- `${PROJECT_ROOT}/artifacts/kaggle/step9/evaluation/step9_stratified_metrics.csv`
- `${PROJECT_ROOT}/artifacts/kaggle/step9/evaluation/step9_per_complex_metrics.csv`
- `${PROJECT_ROOT}/artifacts/kaggle/step9/evaluation/step9_complex_bootstrap_summary.csv`
- `${PROJECT_ROOT}/artifacts/kaggle/step9/evaluation/step9_evaluation_summary.json`
