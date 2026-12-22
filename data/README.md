# Local source EEG data (not included in Git)

Source: [OpenNeuro ds005620 v1.0.0](https://openneuro.org/datasets/ds005620/versions/1.0.0), [DOI](https://doi.org/10.18112/openneuro.ds005620.v1.0.0). The tagged [dataset_description.json](https://github.com/OpenNeuroDatasets/ds005620/blob/1.0.0/dataset_description.json) specifies CC0.

The study cohort is a subset of ten participants: 1010, 1033, 1046, 1055, 1057, 1060, 1062, 1064, 1067, 1071. Each has three selected recordings (EO, EC, sed2 rest run 1). This is not the full source dataset.

## Selective download and integrity verification

From the repository root, Python 3.10+ is sufficient; no AWS account or CLI is required:

```bash
python scripts/acquire_data.py --subjects 1010
python scripts/acquire_data.py --subjects 1010 --verify-only
```

The original single-subject pilot requires 858 MB (decimal); the expanded validation pilot (1010, 1033, 1046) totals approximately 2.57 GB. The full selected cohort requires approximately 8.513 GB. To reproduce the expanded pilot, pass `--subjects 1010 1033 1046`. Only when ready, use `python scripts/acquire_data.py --all`. Existing correct files are reused; mismatched files are not overwritten. The downloader writes temporary files and promotes them only after both the byte count and SHA-256 match.

The public S3 export may change over time, so it is **not** by itself a version pin. Every file is checked against `source_manifest.csv`, derived from the SHA256E git-annex keys at the original [1.0.0 tag](https://github.com/OpenNeuroDatasets/ds005620/tree/1.0.0). The manifest covers 90 files (30 recordings × .eeg/.vhdr/.vmrk); it records no direct personal identifiers. If a public S3 file does not match, obtain the file through the exact OpenNeuro snapshot and rerun verification.

The acquired data live in `data/raw/sub-<ID>/eeg/`, ignored by Git. Never commit the recordings. The manifest does not include optional BIDS JSON/TSV sidecars; obtain those from the same source tag for full metadata and events review. Source license CC0 does not remove the need for appropriate attribution and respectful handling of human EEG.

## First analysis

```bash
eeg-study inventory --data-root data/raw --subjects 1010
eeg-study analyze --data-root data/raw --subjects 1010 --out results/new/pilot-1010
python scripts/pilot_qc.py --data-root data/raw --subject 1010 --out results/new/pilot-1010-qc
```

The inventory is a BrainVision structure and length check, not artifact validation. Run checksum verification first. QC does not reject annotations or artifacts automatically; its plots are local exploratory outputs.
