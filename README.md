# EEG Complexity Across Wakefulness and Propofol Sedation

**v1.0.0 · exploratory academic research software · not a validated clinical or scientific study.**

**Author:** Laura Alejandra Pulecio Barbosa. This project originated as an individual undergraduate physics assignment at Universidad Nacional de Colombia, Bogotá, and was subsequently expanded into a reproducible research portfolio. University affiliation describes the academic origin; it does not imply institutional endorsement.

This project explores EEG signal processing and complexity measures across eyes-open rest (EO), eyes-closed rest (EC) and propofol sedation (SED; acquisition sed2). It implements a quality-controlled descriptive reanalysis of six participants (five in a stricter sensitivity analysis) drawn from ten reviewed participants, focusing on C3, C4, P3, P4 and Fz.

## Key descriptive findings

- **Welch PSD:** relative delta power increased under SED versus EO in all six selected participants (median paired +31.41 percentage points); the stricter five showed +27.44 pp. Relative alpha decreased even though absolute alpha power increased. Residual slow artifacts and reference effects remain possible explanations.
- **Histogram Shannon entropy:** the median paired SED–EO change was +1.453 bits, but −0.006 bits after within-condition amplitude standardization. This is evidence of amplitude-distribution sensitivity, not an increase in temporal complexity.
- **Wavelets:** db2 DWT and complex Morlet CWT were recomputed on independent, matched five-second epochs. The primary CWT support begins near 1.96 Hz; lower target scales are masked. Nominal DWT components are not physiological bands. CWT intensity is not calibrated PSD.
- **Scaling:** R/S, DFA1 and Higuchi diagnostics are finite-scale exploratory estimates. Historical Hurst values have 44 unresolved discrepancies among 600 comparisons. No claim of long-range dependence or clinical significance is made.

![Paired relative EEG band power, individual participants and medians](results/epochwise_psd/paired_relative_band_power.svg)

![Group Morlet wavelet intensity by condition, unsupported scales masked](results/epochwise_wavelets/cwt_global_intensity.svg)

The sample is small, nonrandom and conditional on frozen QC availability. No inferential statistics, causal or consciousness claims, or expert clinical artifact certification are provided. For exact numerical definitions, sensitivity analyses and limitations, see the linked method documents below.

## Data

The source is [OpenNeuro ds005620 v1.0.0](https://openneuro.org/datasets/ds005620/versions/1.0.0), DOI [10.18112/openneuro.ds005620.v1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0). This repository contains no raw signals. Download selected recordings with the SHA-256-verified acquisition script (see below). Preserve the BrainVision .vhdr/.vmrk/.eeg triplets. The tagged source metadata identifies CC0. The original source code in this repository is licensed separately under the [MIT License](LICENSE). See [data instructions](data/README.md) and the [OpenNeuro terms](https://openneuro.org/terms); do not attempt reidentification.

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

Python 3.10+ is declared, with Linux/Python 3.12.16 used for the reference and release audit. Create an isolated environment and install the main EEG, QC and ICA extras for all scripts:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[eeg,qc,ica]'
```

For the exact package versions in the 23 December 2026 Linux x86_64 / Python 3.12.16 reference environment (not a cross-platform or hashed lock):

```bash
python -m pip install -r requirements-reference.txt
python -m pip install --no-deps -e .
```

Run the automated tests (the source workbook re-extraction test skips when the private archive is absent):

```bash
python -m unittest discover -s tests -v
python scripts/verify_release_tables.py
```

The second command verifies committed summaries, frozen selection, source checksum ledger, CWT support and historical discrepancy count without downloading raw EEG. It does not replace a raw-data rerun.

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

## Reproduce the main results

The definitive exploratory outputs are the frozen epoch-wise analyses, not the uncensored baseline CLI example above. The six-subject download is approximately 5.12 GB. Use fresh output directories.

1. Follow [PSD reanalysis](docs/EPOCHWISE_PSD_REANALYSIS.md) to regenerate Welch estimates.
2. Follow [Shannon reanalysis](docs/EPOCHWISE_SHANNON_REANALYSIS.md) to reconstruct matched epochs and amplitude entropy.
3. Follow [wavelet reanalysis](docs/EPOCHWISE_WAVELET_REANALYSIS.md) to reproduce db2/Morlet analyses.
4. See [finite-scale scaling diagnostics](docs/SCALING_PILOT.md) for the separate contiguous-window validation.

Each downstream script verifies the frozen source selection and refuses mismatches. The committed CSV/figures are descriptive aggregate outputs; the original private workbooks are not needed for the main workflow.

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

## Citation and publication

If you reuse the project, cite the author and repository using [CITATION.cff](CITATION.cff). Also cite the original dataset: Bajwa, I. J., Nilsen, A. S., Skukies, R., Aamodt, A., Ernst, G., Storm, J. F., and Juel, B. E., *A repeated awakening study exploring the capacity of complexity measures to capture dreaming during propofol sedation*, OpenNeuro ds005620 v1.0.0, [DOI: 10.18112/openneuro.ds005620.v1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0), CC0. The source ethics approval is reported in the tagged metadata (REK 2015/1520); this repository does not claim independent ethics approval.

See [release audit](docs/RELEASE_AUDIT.md) and [changelog](CHANGELOG.md).

The original scripts and manuscript are archived separately, unchanged for reference, and are not executable project modules. The spreadsheets include ancillary material and are excluded from version control. The historical CSVs contain only study IDs, channels, conditions, aggregate feature values and source-row provenance; the author has approved sharing these derived results and provenance. The original software is distributed under the [MIT License](LICENSE); source dataset records remain subject to their separate CC0 attribution and use terms, and the private archive is not distributed. Do not redistribute raw individual recordings from this repository or misrepresent the exploratory results. See the [public release checklist](docs/PUBLIC_RELEASE_CHECKLIST.md).
