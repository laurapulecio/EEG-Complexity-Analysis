# EEG Complexity Across Wakefulness and Propofol Sedation

**Private exploratory portfolio checkpoint, v0.1.0 — reproducible descriptive reanalysis; not a validated scientific study. Public release pending owner review.**

An EEG signal-processing and nonlinear time-series analysis project examining ten participants in three conditions: eyes open (EO), eyes closed (EC), and propofol sedation (SED; acquisition sed2). Five channels (C3, C4, P3, P4, Fz) are selected. The original work investigated spectral content, wavelets, Shannon entropy and Hurst-like scaling.

## Data

The source is [OpenNeuro ds005620 v1.0.0](https://openneuro.org/datasets/ds005620/versions/1.0.0), DOI [10.18112/openneuro.ds005620.v1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0). This draft contains no raw signals. Download selected recordings with the SHA-256-verified acquisition script (see below). Preserve the BrainVision .vhdr/.vmrk/.eeg triplets. The tagged source metadata identifies CC0; the software license for this project remains undecided. See [data instructions](data/README.md). Confirm the dataset citation, license and participant-use terms before public release.

## What is currently reproducible?

| Component | Status |
|---|---|
| Historical Excel to tidy CSV (900 observations) | Verified and tested |
| Signal-processing and scaling code on synthetic signals | Tested |
| BrainVision file discovery and basic byte-size checks | Tested on synthetic files |
| Source recordings and cohort QC | All 30 recordings SHA-256 verified; quality-only automatic extension across all ten; no additional common-start guarded 20 s subjects |
| Welch PSD and DWT/Morlet CWT | Corrected estimators tested and executed on two matched 20 s pilot subjects; preprocessing sensitivity documented |
| Finite-scale R/S, DFA1 and Higuchi diagnostics | Synthetic recovery, filter and surrogate controls; two-participant pilot, no long-memory claim |
| Historical Hurst table reconciliation | 44 of 600 discrepant cells catalogued against manuscript; truth unresolved |
| Electrode-locality review | Native-rate neighbor corroboration across seven extension subjects; eight additional reference candidates tested, no new matched 20 s participants |
| Extended awake-recording QC | Five-minute awake recordings screened on the original grid with frozen center-trained OLS; see feasibility tables |
| Epoch-wise PSD reanalysis | Actual source signals; six participants (five stricter), equal four accepted 5 s epochs per state; absolute/relative power, paired descriptive changes and plots, no inference |
| Epoch-wise Shannon reanalysis | Frozen PSD-matched six / stricter five; common histogram bins, amplitude-standardized sensitivity and matched historical comparison; no temporal inference |
| Epoch-wise DWT and CWT | Six / stricter five participants, independently transformed PSD-matched epochs, db2 reconstruction and Morlet support checks, paired descriptive summaries and aggregate figures |
| Statistical inference | Pending |

The historical tables are preserved as observations from the original project, not newly computed signals. The proposed reanalysis intentionally changes several estimators and parameters; it is **not** an exact reproduction of the original scripts. See [technical audit](docs/AUDIT.md), [first real-data pilot](docs/PILOT_1010.md), [ocular-regression sensitivity](docs/EOG_SENSITIVITY_1010.md), [reference and residual artifact review](docs/REFERENCE_REVIEW_1010.md), [three-participant validation pilot](docs/VALIDATION_PILOT.md), [residual artifact rejection review](docs/ARTIFACT_REVIEW.md), and [balanced ICA and ordinal entropy pilot](docs/ICA_AND_ORDINAL_PILOT.md), and [matched spectral/wavelet pilot](docs/SPECTRAL_WAVELET_PILOT.md), and [finite-scale and historical Hurst diagnostics](docs/SCALING_PILOT.md), and [cohort QC checkpoint](docs/COHORT_QC_CHECKPOINT.md), and [electrode evidence and refit sensitivity](docs/ELECTRODE_EVIDENCE_REVIEW.md), and [extended awake-context QC](docs/AWAKE_CONTEXT_REVIEW.md), and [epoch-wise PSD reanalysis](docs/EPOCHWISE_PSD_REANALYSIS.md), and [epoch-wise Shannon reanalysis](docs/EPOCHWISE_SHANNON_REANALYSIS.md), and [epoch-wise wavelet reanalysis](docs/EPOCHWISE_WAVELET_REANALYSIS.md).

## Setup

Use Python 3.10 or newer (3.12 used for the current core tests). Install the full EEG stack on a compatible local environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[eeg]'
```

For the exact package versions in the 23 December 2026 Linux x86_64 / Python 3.12.16 reference environment (not a cross-platform or hashed lock):

```bash
python -m pip install -r requirements-reference.txt
python -m pip install --no-deps -e .
```

Run the automated tests (the source workbook re-extraction test skips when the private archive is absent):

```bash
python -m unittest discover -s tests -v
```

Rebuild historical results into a separate directory (requires the three original workbooks in the local, ignored archive; these are not part of the repository):

```bash
eeg-study historical --out results/new/historical-check
```

Acquire and verify the three recordings for the first subject (858 MB; no account required):

```bash
python scripts/acquire_data.py --subjects 1010
python scripts/acquire_data.py --subjects 1010 --verify-only
```

Check recording completeness before analysis:

```bash
eeg-study inventory --data-root data/raw --subjects 1010
```

Run only the first subject to verify the experimental pipeline:

```bash
eeg-study analyze --data-root data/raw --subjects 1010 --out results/new/pilot
```

The analysis command refuses to overwrite an existing output directory. A successful run saves exploratory metrics and a run configuration manifest. It does not implement artifact rejection or validate scientific conclusions. The output should not be treated as final research evidence. Run the auxiliary and common-mode checks and generate local diagnostic plots with `python scripts/pilot_qc.py --data-root data/raw --subject 1010 --out results/new/pilot-1010-qc`.

The full-scalp reference and residual artifact pilot is separate from the unchanged baseline. Install the optional AutoReject dependencies and follow [the three-participant validation instructions](docs/VALIDATION_PILOT.md). The candidate reference/ocular procedure was evaluated on three subjects, but pooled automatic epoch rejection removed all sedated epochs in two. The amplitude-standardized entropy sensitivity demonstrated strong dependence on amplitude scale. The [residual artifact review](docs/ARTIFACT_REVIEW.md) adds explicit exclusion/review-hold masks and a deterministic matched-contiguous-window selector; no three-condition 30 s interval passes the guarded pilot rule. The [ICA/ordinal pilot](docs/ICA_AND_ORDINAL_PILOT.md) compares held-out ocular ICA to revised regression under documented channel/epoch exclusions; two participants provide exploratory guarded 20 s OLS excerpts, one provides an ICA excerpt, and none provides a guarded 30 s excerpt. The [spectral/wavelet pilot](docs/SPECTRAL_WAVELET_PILOT.md) regenerated Welch, db2 and Morlet summaries on those same windows, corrected the historical DWT and CWT frequency handling, and documented preprocessing and estimator sensitivity. The [scaling pilot](docs/SCALING_PILOT.md) validates R/S, DFA1 and Higuchi numerically against synthetic controls and documents scale, filter and phase-surrogate sensitivity; the historical 44 conflicting result cells are catalogued without altering the originals. The [cohort QC extension](docs/COHORT_QC_CHECKPOINT.md) verifies 90 source files across all ten participants and transfers the fixed screen/ocular protocol without feature computation; seven new subjects yield no common-start guarded 20 s interval. A different-start same-duration sensitivity is reported but not adopted. No final cohort protocol has been approved.

## Layout

- `src/eegstudy/` — proposed modular implementation and historical extraction
- `tests/` — automated core, source acquisition and wavelet tests
- `scripts/` — SHA-256 verified selective download, exploratory pilot QC, and explicitly separate ocular and reference/artifact sensitivity runs
- `results/historical/` — normalized archived values, with source workbook, sheet and row
- `results/pilot_spectral/`, `figures/pilot_spectral/` — explicitly exploratory participant-level aggregate spectral outputs (no waveform samples)
- `results/pilot_scaling/`, `figures/pilot_scaling/` — finite-scale exploratory summaries; `results/historical/reconciliation/` — numeric discrepancy ledger
- `results/cohort_qc/` — source verification, participant availability and aggregate quality-only summaries
- `results/epochwise_wavelets/` — PSD-matched db2/Morlet descriptive tables, operational support and group figures
- Original plots, scripts, manuscript and workbooks are preserved separately in the private local checkpoint; they are deliberately not committed.
- `docs/` — audit and next steps

## Provenance and publication

The original scripts and manuscript are archived separately, unchanged for reference, and are not executable project modules. The spreadsheets include ancillary material and are excluded from version control. The historical CSVs contain only study IDs, channels, conditions, aggregate feature values and source-row provenance; confirm derived-data sharing terms before changing repository visibility. No software license has been chosen. Do not upload the private archive, raw EEG or draft results blindly. Attribution, authorship, licensing and scientific interpretation must be reviewed before release. See the [public release checklist](docs/PUBLIC_RELEASE_CHECKLIST.md).
