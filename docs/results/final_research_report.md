# AbParatope — Final Research Report

**Project:** Antibody paratope prediction using antibody residue context and antigen sequence context
**Dataset:** SAbDAb2 ML dataset v0.3.0
**Primary target:** `contact_5_0A`
**Report status:** Research freeze after Steps 1–9
**Generated:** 2026-12-29T15:44:59+01:00

## Executive summary

AbParatope is a structural-bioinformatics and machine-learning project that predicts whether an antibody residue participates in an antibody–antigen interface. The workflow curates antibody–antigen structures, derives residue-level labels and IMGT-aware features, constructs a leakage-controlled grouped split, trains a sequence-only baseline and an antigen-aware cross-attention model, and evaluates both models on the same untouched test set.

The antigen-aware model (Step 8) outperformed the sequence-only baseline (Step 7) on the official test set. PR-AUC increased from **0.57629** to **0.60270**, while MCC at validation-selected thresholds increased from **0.56366** to **0.59734**. The independent Step 8 audit passed 82/82 checks, and the corrected Step 9 comparative evaluation passed 53/53 checks.

This is evidence that the antigen-aware architecture is a stronger model in this experiment. Because the two models differ in architecture as well as input context, these results do **not** isolate the causal contribution of antigen amino-acid identity. A matched masked-antigen ablation remains future work, not a completed experiment.

## 1. Research question

Can antibody residue-level sequence context, augmented with the sequence of the paired protein/peptide antigen, improve prediction of antibody–antigen interface residues compared with a sequence-only antibody baseline?

The task is framed as binary residue classification. Each eligible antibody residue receives a label based on its structural proximity to an eligible antigen chain. The principal modelling target is the 5.0 Å contact definition (`contact_5_0A`).

## 2. Dataset and structural curation

The project uses the SAbDAb2 ML dataset v0.3.0 (Zenodo DOI: [10.5281/zenodo.23343734](https://doi.org/10.5281/zenodo.23343734)). The source split metadata contains 16,415 complexes. For contact-label construction, the project selected complexes with at least one `PROTEIN` or `PEPTIDE` antigen chain; DNA, RNA, hapten, ion and sugar components were not used as contact-label antigen sequences. Sequence-similarity grouping retained the broader source antigen-aware grouping metadata to reduce split leakage.

The Step 4 manifest records **7,684 eligible complexes**: **6,377** in the official training side and **1,307** in the official test side. The structural-processing pipeline parsed all eligible complexes successfully (7,684/7,684); no eligible-structure parse failures were reported. The Step 4 deep-QC report is retained with the project artifacts.

Residue contact labels are based on the minimum Euclidean distance between non-hydrogen antibody atoms and non-hydrogen atoms in selected protein/peptide antigen chains. Contact labels were produced at 4.5 Å, 5.0 Å and 5.5 Å; the model comparison in this report uses 5.0 Å.

## 3. Feature engineering and leakage-controlled partitions

The residue-level model inputs comprise 11 features:

1. `aa_center_code`
2. `aa_m2_code`
3. `aa_m1_code`
4. `aa_p1_code`
5. `aa_p2_code`
6. `chain_role_code`
7. `imgt_region_code`
8. `imgt_position_int`
9. `imgt_position_known`
10. `relative_position`
11. `has_insertion`

Residue identifiers, chain/complex metadata, partition labels and target labels are metadata or targets, not model inputs. The project used the SAbDAb2 `ab_ag_cluster` connected-component grouping and kept the official test complexes untouched. Of the 6,377 eligible official-training complexes, 5,420 were assigned to model training and 957 to validation. The 1,307 official test complexes remained held out.

| Partition | Complexes | Residue rows |
|---|---:|---:|
| Train | 5,420 | 1,102,870 |
| Validation | 957 | 205,073 |
| Official test | 1,307 | 272,934 |

The partition was group-based rather than residue-random, with the aim of preventing related antibody–antigen sequence groups from appearing across model partitions. Step 6's final package audit passed 78/78 checks.

## 4. Models

### Step 7 — sequence-only baseline

The baseline uses local antibody residue sequence context and the engineered residue features, without paired antigen sequence input. It was trained on Kaggle GPU. Its checkpoint, training history, validation predictions, test predictions and metrics are retained under the Step 7 remote-output directory.

### Step 8 — antigen-aware cross-attention model

The antigen-aware model uses the same 11 antibody residue features and adds the resolved sequence of every selected protein/peptide antigen chain for the corresponding complex. Antigen chain-type tokens and explicit chain separators preserve multi-chain structure. The model combines antibody residue embeddings and a two-layer antibody Transformer encoder with an antigen embedding/CNN encoder and four-head cross-attention. The hidden dimension is 96.

The Step 8 training run used a Tesla T4 GPU, batch size 8, learning rate 0.0005, weight decay 0.0001, positive-class weight approximately 8.8538, seed 20261229, and early stopping based on validation PR-AUC. The best checkpoint was selected at epoch 2 (validation PR-AUC 0.66287); training stopped after five epochs under the configured patience rule.

## 5. Evaluation protocol

Both models predict the same `contact_5_0A` target on exactly the same 272,934 test residues from 1,307 test complexes. Thresholds were selected on the validation partition by maximizing MCC; the test set was not used for threshold selection, early stopping or checkpoint selection.

- Step 7 validation-selected threshold: **0.760**.
- Step 8 validation-selected threshold: **0.765**.
- Ranking metrics (PR-AUC and ROC-AUC) are threshold-independent.
- Threshold-dependent metrics use each model's own validation-selected threshold.
- Step 9 also reports stratified performance by heavy/light chain and IMGT region.
- Paired bootstrap confidence intervals resample complexes rather than individual residues to account for within-complex dependence.

## 6. Overall official test results

| Metric | Step 7: sequence-only | Step 8: antigen-aware | Change (Step 8 − Step 7) |
|---|---:|---:|---:|
| PR-AUC | 0.57629 | **0.60270** | +0.02641 |
| ROC-AUC | 0.93511 | **0.94151** | +0.00640 |
| MCC | 0.56366 | **0.59734** | +0.03368 |
| F1 | 0.60665 | **0.63451** | +0.02787 |
| Precision | 0.50279 | **0.52355** | +0.02076 |
| Recall | 0.76457 | **0.80517** | +0.04060 |
| Brier score | 0.10941 | **0.10128** | -0.00813 |
| Log loss | 0.34190 | **0.31666** | -0.02524 |

The test-set positive prevalence was approximately **10.83%**. The absolute PR-AUC improvement was **+0.02641**; the ROC-AUC improvement was **+0.00640**; and MCC improved by **+0.03368**. Brier score and log loss were also lower for Step 8 in this evaluation. These probability scores are useful comparative measures but should not be interpreted as proof of perfect probability calibration.

## 7. Stratified results

The following are micro-averaged residue-level metrics within each chain/region stratum. Each model uses its own validation-selected threshold for MCC.

| Group | Residues | Positive residues | Step 7 AP | Step 8 AP | Δ AP | Step 7 MCC | Step 8 MCC | Δ MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chain:heavy | 160,123 | 21,293 | 0.5980 | 0.6196 | +0.0216 | 0.5746 | 0.6114 | +0.0368 |
| chain:light | 112,811 | 8,266 | 0.5133 | 0.5484 | +0.0351 | 0.5216 | 0.5475 | +0.0259 |
| region:CDR1 | 18,943 | 6,034 | 0.5414 | 0.5967 | +0.0553 | 0.2268 | 0.4377 | +0.2108 |
| region:CDR2 | 13,465 | 4,793 | 0.5842 | 0.5892 | +0.0050 | 0.3495 | 0.3014 | -0.0481 |
| region:CDR3 | 31,509 | 13,699 | 0.6354 | 0.6494 | +0.0141 | 0.3972 | 0.4243 | +0.0270 |
| region:FR1 | 58,081 | 169 | 0.0351 | 0.0459 | +0.0108 | 0.0217 | 0.0090 | -0.0128 |
| region:FR2 | 39,798 | 1,996 | 0.4291 | 0.4409 | +0.0118 | 0.3864 | 0.4564 | +0.0700 |
| region:FR3 | 86,870 | 2,771 | 0.4038 | 0.4153 | +0.0115 | 0.4071 | 0.4452 | +0.0380 |
| region:FR4 | 24,268 | 97 | 0.0419 | 0.1095 | +0.0676 | 0.0334 | 0.2325 | +0.1991 |
| heavy:CDR1 | 10,810 | 3,655 | 0.5703 | 0.5936 | +0.0233 | 0.2130 | 0.4715 | +0.2585 |
| heavy:CDR2 | 10,301 | 4,068 | 0.5954 | 0.6127 | +0.0173 | 0.2756 | 0.2331 | -0.0424 |
| heavy:CDR3 | 21,607 | 10,409 | 0.6455 | 0.6558 | +0.0103 | 0.3558 | 0.4013 | +0.0455 |
| heavy:FR1 | 32,082 | 115 | 0.0402 | 0.0563 | +0.0161 | 0.0252 | 0.0105 | -0.0147 |
| heavy:FR2 | 22,220 | 1,339 | 0.4548 | 0.4817 | +0.0269 | 0.4221 | 0.4728 | +0.0507 |
| heavy:FR3 | 49,639 | 1,634 | 0.4900 | 0.4889 | -0.0010 | 0.4839 | 0.4936 | +0.0097 |
| heavy:FR4 | 13,464 | 73 | 0.0529 | 0.1443 | +0.0914 | 0.0372 | 0.2668 | +0.2296 |
| light:CDR1 | 8,133 | 2,379 | 0.5016 | 0.5970 | +0.0955 | 0.2357 | 0.3883 | +0.1526 |
| light:CDR2 | 3,164 | 725 | 0.5020 | 0.4448 | -0.0572 | 0.5282 | 0.4069 | -0.1213 |
| light:CDR3 | 9,902 | 3,290 | 0.6027 | 0.6303 | +0.0276 | 0.4422 | 0.4317 | -0.0105 |
| light:FR1 | 25,999 | 54 | 0.0261 | 0.0259 | -0.0002 | 0.0000 | -0.0003 | -0.0003 |
| light:FR2 | 17,578 | 657 | 0.4350 | 0.3316 | -0.1034 | 0.3601 | 0.4159 | +0.0559 |
| light:FR3 | 37,231 | 1,137 | 0.3014 | 0.2842 | -0.0171 | 0.2688 | 0.3655 | +0.0967 |
| light:FR4 | 10,804 | 24 | 0.0055 | 0.0020 | -0.0035 | 0.0000 | 0.0000 | +0.0000 |

The largest PR-AUC gain was observed in light-chain CDR1. Improvements were also observed in heavy-chain CDR1 and CDR2 and light-chain CDR3. However, the antigen-aware model did not improve every subgroup: light-chain CDR2 and light-chain FR2 had lower PR-AUC, and some subgroups showed lower MCC despite better ranking metrics. These subgroup analyses are exploratory; small positive counts, especially in FR1 and FR4, make some estimates unstable. The full stratified table is available as `step9_stratified_metrics.csv`.

## 8. Paired complex-level bootstrap

The Step 9 bootstrap estimates the mean change in per-complex metrics (Step 8 minus Step 7). It is not a confidence interval for the global micro-averaged residue-level metric.

| Measure | Complexes | Mean delta | Median delta | 95% bootstrap CI |
|---|---:|---:|---:|---:|
| paired per-complex average-precision delta (Step8 - Step7) | 1,306 | +0.02610 | +0.01500 | [+0.02212, +0.03009] |
| paired per-complex MCC delta (Step8 - Step7) | 1,307 | +0.02834 | +0.04035 | [+0.02451, +0.03220] |
| paired per-complex recall delta (Step8 - Step7) | 1,307 | +0.03920 | +0.05000 | [+0.03386, +0.04486] |

The reported intervals exclude zero for the three evaluated per-complex changes. They describe sampling variability over complexes in this particular held-out test set; they do not capture training-seed variability, dataset shift, or performance on an independent external cohort.

## 9. Quality assurance and reproducibility

The completed pipeline includes structural processing, EDA, chain-role audits, feature engineering, grouped partitioning, remote model training and independent prediction audits.

- Step 4 deep structural QC: PASS (20/20 checks in the corrected report).
- Step 5 chain-role mapping audit: PASS (13/13 checks).
- Step 6 final grouped-feature audit: PASS (78/78 checks).
- Step 8 independent prediction audit: PASS (82/82 checks).
- Step 9 corrected stratified evaluation: PASS (53/53 checks).

The Step 8 independent audit verified residue-key coverage, unique keys, residue metadata, label equality to Step 6, valid probabilities, threshold decisions, and independently recomputed metrics. Step 9 verified both models' prediction keys and labels against Step 6, and independently reproduced the official Step 7 and Step 8 test metrics.

A SHA-256 artifact manifest is supplied alongside this report to support local provenance checking. The training scripts, dataset-preparation scripts, audit scripts, metrics, checkpoints and predictions should be retained in their respective project folders. Do not commit credentials, Kaggle tokens, private keys, or large/source datasets to a public repository. Before publication, verify the redistribution terms for all source datasets and structural files; provide acquisition instructions and checksums where redistribution is not permitted.

## 10. Limitations and future work

1. **No matched antigen ablation:** Step 7 and Step 8 differ in architecture and inputs. A masked-antigen model using the Step 8 architecture would help isolate the information contribution of antigen sequence identity.
2. **Single principal training run per model:** The reported comparison does not quantify random-seed variability. Multi-seed training would strengthen robustness claims.
3. **Single benchmark dataset and held-out split:** External validation on a different antibody–antigen collection is needed to assess generalization.
4. **One primary contact threshold:** The main models were evaluated at 5.0 Å. Separate models or sensitivity experiments at 4.5 Å and 5.5 Å could test label-definition sensitivity.
5. **Subgroup uncertainty:** Some chain/region strata contain relatively few positive residues, and multiple subgroup comparisons were explored without multiplicity adjustment.
6. **Model interpretation:** Cross-attention weights are not automatically causal explanations. Additional perturbation or attribution analysis would be needed before making mechanistic claims.
7. **Probability calibration:** Weighted binary cross-entropy affects probability interpretation. Calibration should be explicitly evaluated if probabilities are to be used quantitatively.

## 11. Conclusion

Within this SAbDAb2 v0.3.0 grouped evaluation, the antigen-aware cross-attention model outperformed the sequence-only baseline on overall test PR-AUC, ROC-AUC, MCC, F1, precision and recall, and had lower Brier score and log loss. The corrected per-complex bootstrap intervals were positive for average precision, MCC and recall. Gains were not uniform across all antibody regions, with light-chain CDR1 showing a particularly strong ranking improvement and light-chain CDR2/FR2 remaining areas for investigation.

The defensible conclusion is that **the Step 8 antigen-aware model outperformed the Step 7 sequence-only baseline in this benchmark**. The available experiments do not yet establish that antigen sequence identity alone caused the improvement, nor do they establish generalization beyond this dataset. Those questions are appropriately listed as future work.

## 12. Primary data reference

SAbDAb2 ML dataset v0.3.0, Zenodo: [https://doi.org/10.5281/zenodo.23343734](https://doi.org/10.5281/zenodo.23343734).

---

*Generated automatically by the AbParatope Step 10 final-report Bash workflow. The report is based on the locally saved, previously audited Step 4–9 artifacts.*
