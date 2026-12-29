# AbParatope Step 6 — final grouped-feature package audit

**Status: PASS**

- Checks passed: **78**
- Checks failed: **0**

## Partition totals

| Partition | Complexes | Residue rows | 4.5 Å positives | 5.0 Å positives | 5.5 Å positives |
|---|---:|---:|---:|---:|---:|
| model_train | 5,420 | 1,102,870 | 100,561 | 111,923 | 123,673 |
| validation | 957 | 205,073 | 19,120 | 21,140 | 23,494 |
| official_test | 1,307 | 272,934 | 26,495 | 29,559 | 32,737 |

## Explicit model schema

**Only these 11 columns are model inputs:**

`aa_center_code`, `aa_m2_code`, `aa_m1_code`, `aa_p1_code`, `aa_p2_code`, `chain_role_code`, `imgt_region_code`, `imgt_position_int`, `imgt_position_known`, `relative_position`, `has_insertion`

**Targets (never model inputs):** `contact_4_5A`, `contact_5_0A`, `contact_5_5A`.

**Metadata (never model inputs):** `INSTANCE`, `official_ab_ag_split`, `model_partition`, `chain_id`, `residue_ordinal_in_chain`, `auth_seq_id_IMGT`, `insertion_code`, `amino_acid`, `imgt_region`, `chain_length`.

The authoritative schema is `step7_model_input_schema.json`.

## Checks

- PASS — Step 4 corrected deep-QC summary parses as JSON: step4_deep_qc_corrected_summary.json
- PASS — Step 5 EDA summary parses as JSON: step5_eda_summary.json
- PASS — Step 5 corrected chain-role summary parses as JSON: chain_role_audit_corrected_summary.json
- PASS — Step 6 feature-preparation summary parses as JSON: step6_summary.json
- PASS — Step 6 grouped-partition summary parses as JSON: step6_grouped_partition_summary.json
- PASS — Step 4 corrected deep-QC is PASS: PASS
- PASS — Step 5 EDA status is PASS: PASS
- PASS — Step 5 corrected role audit is PASS: PASS
- PASS — Step 6 feature preparation is ready: PASS_FEATURES_READY_VALIDATION_PENDING
- PASS — Grouped partition creation status is PASS: PASS_GROUPED_PARTITIONS_CREATED
- PASS — required output exists: source_train: train_residue_features.csv.gz
- PASS — required output exists: source_test: test_residue_features.csv.gz
- PASS — required output exists: train: train_residue_features.csv.gz
- PASS — required output exists: validation: validation_residue_features.csv.gz
- PASS — required output exists: test: test_residue_features.csv.gz
- PASS — required output exists: complex_manifest: complex_partition_manifest.csv
- PASS — required output exists: group_assignments: training_group_assignments.csv
- PASS — required output exists: cluster_map: sequence_cluster_to_component.csv
- PASS — required output exists: blank_slots: non_graph_blank_cluster_slots.csv
- PASS — required output exists: codebook: feature_codebook.json
- PASS — Feature codebook parses as JSON: feature_codebook.json
- PASS — packaged non-graph blank-slot audit has 1,825 valid rows: rows=1825; invalid=0; types={'ION': 344, 'HAPTEN': 677, 'SUGAR': 804}
- PASS — complex counts match reported grouped split: {'model_train': 5420, 'validation': 957, 'official_test': 1307, 'official_train_before_validation_partition': 6377}
- PASS — residue row counts match reported grouped split: {'model_train': 1102870, 'validation': 205073, 'official_test': 272934, 'total': 1580877}
- PASS — official test is marked unmodified: False
- PASS — grouping field is ab_ag_cluster: ab_ag_cluster
- PASS — component and cluster-conflict counts are zero: {'cluster_group_conflicts': 0, 'component_group_conflicts': 0, 'cross_split_groups': 0}
- PASS — train table contains all required columns: missing=[]
- PASS — train table contains the 11 explicit model features: aa_center_code;aa_m2_code;aa_m1_code;aa_p1_code;aa_p2_code;chain_role_code;imgt_region_code;imgt_position_int;imgt_position_known;relative_position;has_insertion
- PASS — train row count matches expected: observed=1102870; expected=1102870
- PASS — train complex count matches expected: observed=5420; expected=5420
- PASS — train rows declare the correct model partition: wrong_rows=0
- PASS — train rows retain the correct official split: wrong_rows=0
- PASS — train labels are binary: invalid_label_values=0
- PASS — train residue keys are complete: missing_key_fields=0
- PASS — train residue keys are unique across all partitions: duplicate_keys=0
- PASS — train positive count matches grouped summary for contact_4_5A: observed=100561; expected=100561
- PASS — train positive count matches grouped summary for contact_5_0A: observed=111923; expected=111923
- PASS — train positive count matches grouped summary for contact_5_5A: observed=123673; expected=123673
- PASS — validation table contains all required columns: missing=[]
- PASS — validation table contains the 11 explicit model features: aa_center_code;aa_m2_code;aa_m1_code;aa_p1_code;aa_p2_code;chain_role_code;imgt_region_code;imgt_position_int;imgt_position_known;relative_position;has_insertion
- PASS — validation row count matches expected: observed=205073; expected=205073
- PASS — validation complex count matches expected: observed=957; expected=957
- PASS — validation rows declare the correct model partition: wrong_rows=0
- PASS — validation rows retain the correct official split: wrong_rows=0
- PASS — validation labels are binary: invalid_label_values=0
- PASS — validation residue keys are complete: missing_key_fields=0
- PASS — validation residue keys are unique across all partitions: duplicate_keys=0
- PASS — validation positive count matches grouped summary for contact_4_5A: observed=19120; expected=19120
- PASS — validation positive count matches grouped summary for contact_5_0A: observed=21140; expected=21140
- PASS — validation positive count matches grouped summary for contact_5_5A: observed=23494; expected=23494
- PASS — test table contains all required columns: missing=[]
- PASS — test table contains the 11 explicit model features: aa_center_code;aa_m2_code;aa_m1_code;aa_p1_code;aa_p2_code;chain_role_code;imgt_region_code;imgt_position_int;imgt_position_known;relative_position;has_insertion
- PASS — test row count matches expected: observed=272934; expected=272934
- PASS — test complex count matches expected: observed=1307; expected=1307
- PASS — test rows declare the correct model partition: wrong_rows=0
- PASS — test rows retain the correct official split: wrong_rows=0
- PASS — test labels are binary: invalid_label_values=0
- PASS — test residue keys are complete: missing_key_fields=0
- PASS — test residue keys are unique across all partitions: duplicate_keys=0
- PASS — test positive count matches grouped summary for contact_4_5A: observed=26495; expected=26495
- PASS — test positive count matches grouped summary for contact_5_0A: observed=29559; expected=29559
- PASS — test positive count matches grouped summary for contact_5_5A: observed=32737; expected=32737
- PASS — complex partition manifest has grouping and partition fields: missing=[]; columns=['INSTANCE', 'ab_ag_cluster', 'model_partition', 'official_ab_ag_split']
- PASS — complex partition manifest has 7,684 unique complexes: rows=7684; unique=7684
- PASS — complex partition manifest counts match expected: {'train': 5420, 'validation': 957, 'test': 1307}
- PASS — each ab_ag_cluster stays in one model partition: group_conflicts=0
- PASS — complex manifest split/partition assignments are consistent: errors=0
- PASS — train feature complexes agree with complex partition manifest: mismatches=0
- PASS — validation feature complexes agree with complex partition manifest: mismatches=0
- PASS — test feature complexes agree with complex partition manifest: mismatches=0
- PASS — no complex appears in more than one model partition: {'train_validation': 0, 'train_test': 0, 'validation_test': 0}
- PASS — all 7,684 eligible complexes appear exactly once: unique_union=7684; summed=7684
- PASS — grouped official test table is identical to original Step 6 test table: identical parsed rows=272934
- PASS — training group assignment file contains only train/validation groups: rows=485; invalid=0
- PASS — training group assignment identifiers are unique: duplicate_groups=0
- PASS — training group assignment file has 92 validation groups: validation_groups=92
- PASS — training group assignments agree with complex manifest: mismatches=0

---
Generated by the local Step 6 package repair and audit. Only validation model_partition metadata was corrected; official_ab_ag_split and labels were preserved. No model was trained and no GPU was used.
