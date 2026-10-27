# AIRR-ML-25 — Manual Agent Pilot Dataset Provenance

## Source
- Dataset: AIRR-ML-25 (Adaptive Immune Profiling Challenge 2025)
- Source: Public Kaggle competition dataset
- Training dataset: `train_dataset_1`
- Dataset version/download date: To be documented if available.

## Subset selection
- Original preparation notebook: `03_manual_agent_pilot.ipynb`
- Random seed: 42
- Selected repertoires: 100 (50 positive, 50 negative)
- Selection: Random sampling within each label group, followed by shuffling.
- Sequence column retained: `junction_aa`
- V/J annotations: Excluded from the subset files.
- Initial subset preparation: No sequence deduplication or filtering.

## Storage
- Experiment input directory: `experiment_v0_1/data/experiment_0_1_input/`
- Metadata: `experiment_v0_1/data/experiment_0_1_input/metadata.csv.gz`
- Sequence files: 100 compressed `.tsv.gz` files.
- SHA-256 manifest: `experiment_v0_1/data/agent_subset_dataset1_50pos_50neg_seed42.sha256`

## Verification
Verified on 20 October 2026:
- 100 repertoire files present.
- Balanced labels: 50 positive, 50 negative.
- Unique repertoire IDs and filenames.
- Metadata-file correspondence verified.
- All sequence files contain only the `junction_aa` column.
- Original subset selection reproduced at the metadata level.
- SHA-256 manifest generated for 101 files.

## Notes
- This document describes the initial subset preparation, not the complete preprocessing performed during subsequent scientific analyses.
- Use of the dataset with a remote LLM remains subject to applicable DTU research data management requirements.
