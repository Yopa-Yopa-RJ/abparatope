# AbParatope Step 8 — independent post-training audit (v2, key-aligned labels)

This audit independently checks downloaded prediction files against the original Step 6 residue tables,
recomputes metrics from saved probabilities, and compares Step 8 with the Step 7 same-split baseline.

**Status: PASS**

Checks: 82/82 passed; 0 failed.

## Partition verification

| Partition | Rows | Positive labels | Prevalence |
|---|---:|---:|---:|
| validation | 205,073 | 21,140 | 10.309% |
| test | 272,934 | 29,559 | 10.830% |

## Official test comparison

| Metric | Step 7 sequence-only | Step 8 antigen-aware | Difference |
|---|---:|---:|---:|
| average_precision_pr_auc (threshold 0.5) | 0.576287 | 0.602700 | +0.026413 |
| roc_auc (threshold 0.5) | 0.935109 | 0.941506 | +0.006397 |
| mcc (threshold 0.5) | 0.549730 | 0.566479 | +0.016750 |
| balanced_accuracy (threshold 0.5) | 0.880900 | 0.883406 | +0.002506 |
| precision (threshold 0.5) | 0.407434 | 0.430647 | +0.023213 |
| recall_sensitivity (threshold 0.5) | 0.925234 | 0.913495 | -0.011739 |
| f1 (threshold 0.5) | 0.565740 | 0.585346 | +0.019606 |

### Validation-selected thresholds

| Metric | Step 7 | Step 8 | Difference |
|---|---:|---:|---:|
| average_precision_pr_auc | 0.576287 | 0.602700 | +0.026413 |
| roc_auc | 0.935109 | 0.941506 | +0.006397 |
| mcc | 0.563662 | 0.597345 | +0.033683 |
| balanced_accuracy | 0.836372 | 0.858087 | +0.021716 |
| precision | 0.502792 | 0.523549 | +0.020757 |
| recall_sensitivity | 0.764573 | 0.805169 | +0.040597 |
| f1 | 0.606646 | 0.634514 | +0.027868 |

## Audit checks

- [PASS] Step 8 metrics exists: ${PROJECT_ROOT}/artifacts/kaggle/step8/remote_outputs/abparatope_step8_outputs/antigen_aware_metrics.json
- [PASS] Step 8 metrics parses as JSON: keys=['status', 'model', 'target', 'antigen_sequence_source', 'antigen_chain_types_used', 'antigen_multichain_policy', 'input_features', 'targets_not_used_as_inputs', 'partitions', 'training', 'threshold_policy', 'validation_metrics_at_0_5']
- [PASS] Step 7 baseline metrics exists: ${PROJECT_ROOT}/artifacts/kaggle/step7/remote_outputs/abparatope_step7_outputs/baseline_metrics.json
- [PASS] Step 7 baseline metrics parses as JSON: keys=['status', 'model', 'target', 'input_features', 'targets_not_used_as_inputs', 'partitions', 'training', 'threshold_policy', 'validation_metrics_at_0_5', 'validation_metrics_at_selected_threshold', 'official_test_metrics_at_0_5', 'official_test_metrics_at_validation_selected_threshold']
- [PASS] Step 8 packaged baseline metrics exists: ${PROJECT_ROOT}/artifacts/kaggle/step8/kaggle_dataset/sequence_only_baseline_metrics.json
- [PASS] Step 8 packaged baseline metrics parses as JSON: keys=['status', 'model', 'target', 'input_features', 'targets_not_used_as_inputs', 'partitions', 'training', 'threshold_policy', 'validation_metrics_at_0_5', 'validation_metrics_at_selected_threshold', 'official_test_metrics_at_0_5', 'official_test_metrics_at_validation_selected_threshold']
- [PASS] Step 8 metrics status is COMPLETE: COMPLETE
- [PASS] Step 7 baseline status is COMPLETE: COMPLETE
- [PASS] best model checkpoint exists and is non-empty: 1342661
- [PASS] training history exists and is non-empty: ${PROJECT_ROOT}/artifacts/kaggle/step8/remote_outputs/abparatope_step8_outputs/training_history.csv
- [PASS] packaged baseline matches Step 7 baseline partitions: partition metadata equality
- [PASS] packaged baseline target agrees with Step 7: contact_5_0A vs contact_5_0A
- [PASS] packaged baseline input features agree with Step 7: input feature schema equality
- [PASS] packaged baseline threshold policy agrees with Step 7: threshold policy equality
- [PASS] Step 8 target matches Step 7 target: Step8=contact_5_0A Step7=contact_5_0A
- [PASS] Step 8 partition metadata train_rows: observed=1102870 expected=1102870
- [PASS] Step 7 partition metadata train_rows: observed=1102870 expected=1102870
- [PASS] Step 8 partition metadata validation_rows: observed=205073 expected=205073
- [PASS] Step 7 partition metadata validation_rows: observed=205073 expected=205073
- [PASS] Step 8 partition metadata test_rows: observed=272934 expected=272934
- [PASS] Step 7 partition metadata test_rows: observed=272934 expected=272934
- [PASS] Step 8 partition metadata train_complexes: observed=5420 expected=5420
- [PASS] Step 7 partition metadata train_complexes: observed=5420 expected=5420
- [PASS] Step 8 partition metadata validation_complexes: observed=957 expected=957
- [PASS] Step 7 partition metadata validation_complexes: observed=957 expected=957
- [PASS] Step 8 partition metadata test_complexes: observed=1307 expected=1307
- [PASS] Step 7 partition metadata test_complexes: observed=1307 expected=1307
- [PASS] validation-selected threshold is in [0,1]: 0.7649999999999999
- [PASS] threshold selected on validation only: validation only
- [PASS] MCC is the threshold-selection metric: MCC
- [PASS] test threshold tuning was not performed: False
- [PASS] test was not used for model selection: False
- [PASS] validation predictions exists: ${PROJECT_ROOT}/artifacts/kaggle/step8/remote_outputs/abparatope_step8_outputs/validation_predictions.csv.gz
- [PASS] Step 6 validation source table exists: ${PROJECT_ROOT}/artifacts/kaggle/step6/features/grouped_partitions_v1/validation_residue_features.csv.gz
- [PASS] validation prediction required columns: ['INSTANCE', 'chain_id', 'residue_ordinal_in_chain', 'auth_seq_id_IMGT', 'insertion_code', 'amino_acid', 'imgt_region', 'true_contact_5_0A', 'predicted_probability_5_0A', 'predicted_contact_threshold_0_5', 'predicted_contact_validation_mcc_threshold']
- [PASS] validation source required columns: ['INSTANCE', 'official_ab_ag_split', 'model_partition', 'chain_id', 'residue_ordinal_in_chain', 'auth_seq_id_IMGT', 'insertion_code', 'amino_acid', 'imgt_region', 'chain_length', 'aa_center_code', 'aa_m2_code', 'aa_m1_code', 'aa_p1_code', 'aa_p2_code', 'chain_role_code', 'imgt_region_code', 'imgt_position_int', 'imgt_position_known', 'relative_position', 'has_insertion', 'contact_4_5A', 'contact_5_0A', 'contact_5_5A']
- [PASS] validation prediction row count: 205073 expected 205073
- [PASS] validation source row count: source=205073; predictions=205073
- [PASS] validation prediction residue keys unique: duplicate keys=0
- [PASS] validation source residue keys unique: duplicate keys=0
- [PASS] validation prediction keys exactly match Step 6: prediction-only=0; source-only=0
- [PASS] validation one-to-one key join complete: {'both': 205073, 'left_only': 0, 'right_only': 0}
- [PASS] validation residue metadata auth_seq_id_IMGT matches source: mismatches=0
- [PASS] validation residue metadata insertion_code matches source: mismatches=0
- [PASS] validation residue metadata amino_acid matches source: mismatches=0
- [PASS] validation residue metadata imgt_region matches source: mismatches=0
- [PASS] validation labels are binary and non-null: unique=[0, 1]
- [PASS] validation labels exactly match Step 6: key-aligned mismatches=0; prediction positives=21140; source positives=21140; examples=[]
- [PASS] validation probabilities finite and within [0,1]: min=0.001059223; max=0.995090500
- [PASS] validation stored 0.5 decisions match probabilities: mismatches=0
- [PASS] validation stored validation-threshold decisions match probabilities: threshold=0.765000; mismatches=0
- [PASS] validation 0.5 metrics independently recomputed: recomputed metrics agree with saved JSON (tolerance 2e-6)
- [PASS] validation validation-selected-threshold metrics independently recomputed: recomputed metrics agree with saved JSON (tolerance 2e-6)
- [PASS] test predictions exists: ${PROJECT_ROOT}/artifacts/kaggle/step8/remote_outputs/abparatope_step8_outputs/test_predictions.csv.gz
- [PASS] Step 6 test source table exists: ${PROJECT_ROOT}/artifacts/kaggle/step6/features/grouped_partitions_v1/test_residue_features.csv.gz
- [PASS] test prediction required columns: ['INSTANCE', 'chain_id', 'residue_ordinal_in_chain', 'auth_seq_id_IMGT', 'insertion_code', 'amino_acid', 'imgt_region', 'true_contact_5_0A', 'predicted_probability_5_0A', 'predicted_contact_threshold_0_5', 'predicted_contact_validation_mcc_threshold']
- [PASS] test source required columns: ['INSTANCE', 'official_ab_ag_split', 'model_partition', 'chain_id', 'residue_ordinal_in_chain', 'auth_seq_id_IMGT', 'insertion_code', 'amino_acid', 'imgt_region', 'chain_length', 'aa_center_code', 'aa_m2_code', 'aa_m1_code', 'aa_p1_code', 'aa_p2_code', 'chain_role_code', 'imgt_region_code', 'imgt_position_int', 'imgt_position_known', 'relative_position', 'has_insertion', 'contact_4_5A', 'contact_5_0A', 'contact_5_5A']
- [PASS] test prediction row count: 272934 expected 272934
- [PASS] test source row count: source=272934; predictions=272934
- [PASS] test prediction residue keys unique: duplicate keys=0
- [PASS] test source residue keys unique: duplicate keys=0
- [PASS] test prediction keys exactly match Step 6: prediction-only=0; source-only=0
- [PASS] test one-to-one key join complete: {'both': 272934, 'left_only': 0, 'right_only': 0}
- [PASS] test residue metadata auth_seq_id_IMGT matches source: mismatches=0
- [PASS] test residue metadata insertion_code matches source: mismatches=0
- [PASS] test residue metadata amino_acid matches source: mismatches=0
- [PASS] test residue metadata imgt_region matches source: mismatches=0
- [PASS] test labels are binary and non-null: unique=[0, 1]
- [PASS] test labels exactly match Step 6: key-aligned mismatches=0; prediction positives=29559; source positives=29559; examples=[]
- [PASS] test probabilities finite and within [0,1]: min=0.001049160; max=0.995787440
- [PASS] test stored 0.5 decisions match probabilities: mismatches=0
- [PASS] test stored validation-threshold decisions match probabilities: threshold=0.765000; mismatches=0
- [PASS] test 0.5 metrics independently recomputed: recomputed metrics agree with saved JSON (tolerance 2e-6)
- [PASS] test validation-selected-threshold metrics independently recomputed: recomputed metrics agree with saved JSON (tolerance 2e-6)
- [PASS] same target for Step 7 and Step 8: contact_5_0A
- [PASS] same train/validation/test row and complex counts: partition counts agree
- [PASS] Step 8 test PR-AUC exceeds Step 7: delta=+0.026413
- [PASS] Step 8 test ROC-AUC exceeds Step 7: delta=+0.006397
- [PASS] Step 8 test MCC exceeds Step 7 at validation-selected thresholds: delta=+0.033683
- [PASS] training history contains validation PR-AUC: ['epoch', 'train_weighted_bce', 'validation_pr_auc', 'validation_roc_auc']
- [PASS] best history validation PR-AUC matches saved validation metric: history=0.662870007; metrics=0.662870007
- [PASS] baseline comparison locally available despite null remote field: local baseline metrics files exist

## Notes

- Best validation PR-AUC occurred at history row/epoch 2 (0.662870).
- The remote JSON field sequence_only_baseline_comparison is null. The comparison below was recomputed locally from the packaged Step 7 baseline JSON and the authoritative Step 7 output JSON.

## Interpretation

This is a residue-level evaluation on the official held-out test partition. PR-AUC and ROC-AUC are threshold-independent ranking metrics. Thresholded metrics use either 0.5 for both models or each model's threshold selected on validation only. Positive deltas are descriptive improvements; this audit does not calculate confidence intervals or statistical significance.
