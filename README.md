# EEG Complexity Across Wakefulness and Propofol Sedation

**Private working draft, v0.1.0 — not yet a validated, publishable repository.**

An EEG signal-processing and nonlinear time-series analysis project examining ten participants in three conditions: eyes open (EO), eyes closed (EC), and propofol sedation (SED; acquisition sed2). Five channels (C3, C4, P3, P4, Fz) are selected. The original work investigated spectral content, wavelets, Shannon entropy and Hurst-like scaling.

## Data

The source is [OpenNeuro ds005620 v1.0.0](https://openneuro.org/datasets/ds005620/versions/1.0.0), DOI [10.18112/openneuro.ds005620.v1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0). This draft contains no raw signals. Download the source dataset and place it in `data/raw/` or pass its location explicitly. Preserve the BrainVision .vhdr/.vmrk/.eeg triplets. See [data instructions](data/README.md). Confirm the dataset citation, license and participant-use terms before public release.

## What is currently reproducible?

| Component | Status |
|---|---|
| Historical Excel to tidy CSV (900 observations) | Verified and tested |
| Signal-processing and scaling code on synthetic signals | Tested |
| BrainVision file discovery and basic byte-size checks | Tested on synthetic files |
| Full EEG reanalysis | Implemented as a draft; not run on real recordings |
| DWT and Morlet CWT | Helpers implemented; dependency and validation pending |
| Statistical inference and paper reconciliation | Pending |

The historical tables are preserved as observations from the original project, not newly computed signals. The proposed reanalysis intentionally changes several estimators and parameters; it is **not** an exact reproduction of the original scripts. See [technical audit](docs/AUDIT.md).

## Setup

Use Python 3.10 or newer (3.12 used for the current core tests). Install the full EEG stack on a compatible local environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[eeg]'
```

Run the automated tests (the source workbook re-extraction test skips when the private archive is absent):

```bash
python -m unittest discover -s tests -v
```

Rebuild historical results into a separate directory (requires the three original workbooks in the local, ignored archive; these are not part of the repository):

```bash
eeg-study historical --out results/new/historical-check
```

Check recording completeness before analysis:

```bash
eeg-study inventory --data-root data/raw
```

Run only the first subject to verify the experimental pipeline:

```bash
eeg-study analyze --data-root data/raw --subjects 1010 --out results/new/pilot
```

The analysis command refuses to overwrite an existing output directory. A successful run saves exploratory metrics and a run configuration manifest. It does not implement artifact rejection or validate scientific conclusions. The output should not be treated as final research evidence.

## Layout

- `src/eegstudy/` — proposed modular implementation and historical extraction
- `tests/` — automated core and optional wavelet tests
- `results/historical/` — normalized archived values, with source workbook, sheet and row
- Original plots, scripts, manuscript and workbooks are preserved separately in the private local checkpoint; they are deliberately not committed.
- `docs/` — audit and next steps

## Provenance and publication

The original scripts and manuscript are archived separately, unchanged for reference, and are not executable project modules. The spreadsheets include ancillary material and are excluded from version control. The historical CSVs contain only study IDs, channels, conditions, aggregate feature values and source-row provenance; confirm derived-data sharing terms before changing repository visibility. No software license has been chosen. Do not upload the private archive, raw EEG or draft results blindly. Attribution, authorship, licensing and scientific interpretation must be reviewed before release.
