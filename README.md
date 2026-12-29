# AbParatope

**Antibody paratope-residue prediction with sequence-derived antibody features and antigen-sequence context.**

AbParatope is a structural-bioinformatics and machine-learning project that predicts whether an antibody residue contacts its protein or peptide antigen. The pipeline derives residue-level labels from antibody–antigen complex structures, preserves an antigen-aware grouped train/validation/test split, and compares a sequence-only baseline with an antigen-aware cross-attention model.

## Key result

On the held-out test partition (1,307 complexes; 272,934 antibody residues), the antigen-aware model achieved **0.60270 PR-AUC**, compared with **0.57629 PR-AUC** for the sequence-only baseline.

| Test metric | Sequence-only baseline | Antigen-aware model |
|---|---:|---:|
| PR-AUC (average precision) | 0.57629 | **0.60270** |
| ROC-AUC | 0.93511 | **0.94151** |
| MCC | 0.56366 | **0.59734** |
| F1 | 0.60665 | **0.63451** |
| Precision | 0.50279 | **0.52355** |
| Recall | 0.76457 | **0.80517** |

Thresholds were selected on the validation partition only (0.760 for the baseline and 0.765 for the antigen-aware model). The official test partition was not used for threshold selection, early stopping, or checkpoint selection.

## Data and split

- **Source:** SAbDAb2 Machine Learning Dataset v0.3.0, [Zenodo record 23343734](https://doi.org/10.5281/zenodo.23343734).
- The source release contains 16,415 antibody/complex records; 7,684 eligible protein/peptide-antigen complexes were used for contact-label modelling.
- **Target:** an antibody residue is positive when its minimum heavy-atom distance to a selected antigen chain is at or below 5.0 Å.
- The source antigen-aware grouping metadata (`ab_ag_cluster`) was used to keep related complexes together and prevent group overlap across partitions.
- Final grouped split: 5,420 training complexes, 957 validation complexes, and 1,307 test complexes.
- DNA/RNA and non-protein/peptide antigen types were not used as contact-label inputs in this modelling experiment.

The dataset and raw structure files are **not included** in this repository. The SAbDAb2 dataset is made available under **CC BY 4.0** according to the source catalogue and SAbDAb2 project information. Obtain the source data from the cited record, retain attribution, and check notices applying to underlying third-party structure resources. This repository's MIT license applies only to original project code and documentation, not to the source dataset.

## Modelling

### Sequence-only baseline

A residue-context multilayer perceptron using 11 antibody-residue features: five local amino-acid codes, chain role, IMGT region and position information, relative position, and insertion status.

### Antigen-aware model

An antibody-residue encoder combined with an antigen-sequence CNN encoder and four-head cross-attention. Antigen chain types and chain boundaries are represented explicitly; all selected protein/peptide antigen chains for each complex are included.

## Evaluation and quality control

- Structural processing and residue-label alignment were audited.
- Grouped partition integrity was checked before model training.
- Step 8's independent prediction audit passed **82/82 checks**.
- Step 9's stratified comparison passed **53/53 checks**.
- Paired complex-level bootstrap intervals for the mean per-complex improvement (Step 8 minus Step 7):
  - Average precision: +0.02610 (95% CI +0.02212 to +0.03009; 1,306 complexes with defined AP for both models).
  - MCC: +0.02834 (95% CI +0.02451 to +0.03220; 1,307 complexes).
  - Recall: +0.03920 (95% CI +0.03386 to +0.04486; 1,307 complexes).

Stratified results show heterogeneous effects across chain and IMGT-region groups. For example, light-chain CDR1 PR-AUC improved by about 0.0955, while light-chain CDR2 and FR2 ranking performance declined. Small groups, especially FR4 positives, require cautious interpretation.

## Important interpretation limits

The antigen-aware model outperformed the sequence-only baseline in this experiment, but the two models use different architectures. Therefore, this comparison does **not** isolate the causal contribution of antigen sequence identity from the effect of added architecture/capacity. A matched masked-antigen ablation remains useful future work. The complex-level bootstrap describes uncertainty across sampled test complexes, not across independent external datasets or training seeds. Results are research findings, not a validated clinical or diagnostic tool.

## Repository contents

- `scripts/`: Python source for the staged model and supporting utilities.
- `docs/audits/`: selected structural and model audit reports.
- `docs/results/`: final research report and stratified evaluation report.
- `results/`: compact metrics, stratified summaries, and bootstrap summaries.
- `STAGING_MANIFEST.csv`: file sizes and SHA-256 checksums for the staged release.

The Bash orchestration, patch, and temporary scripts used during project development are intentionally **not included** in this public release. Large datasets, raw structures, model checkpoints, local environments, Kaggle credentials, predictions, and temporary files are also excluded. The Python training source is provided for code inspection; full end-to-end reproduction requires separately obtaining the source dataset and rebuilding the local/Kaggle data-preparation workflow.

## Reproducibility notes

The project was developed with a command-line workflow under WSL and used Kaggle GPU notebooks for deep-learning training. Reproduction requires separately obtaining the source dataset and configuring the Kaggle CLI for your own account. The project-specific shell orchestration scripts are not distributed in this repository.

## Citation

Please cite both the versioned dataset and the SAbDAb2 publication:

1. Capel, H. L., Vavourakis, O., Williams, B. H., Taylor, C., & Deane, C. M. (2026). *SAbDAb2: the structural antibody database in the age of machine learning*. **Nucleic Acids Research**, gkag1091. [https://doi.org/10.1093/nar/gkag1091](https://doi.org/10.1093/nar/gkag1091).
2. Capel, H. L., Vavourakis, O., Williams, B. H., Taylor, C., & Deane, C. M. (2026). *SAbDAb2 Machine Learning Dataset*, v0.3.0. [https://doi.org/10.5281/zenodo.23343734](https://doi.org/10.5281/zenodo.23343734).

## License

Original AbParatope source code and documentation in this repository are released under the [MIT License](LICENSE). The SAbDAb2 dataset is separately made available under CC BY 4.0. See [DATA_AND_LICENSES.md](DATA_AND_LICENSES.md).
