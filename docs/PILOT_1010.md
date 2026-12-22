# First real-data pilot — 22 December 2026

**Execution verified; scientific validation pending.** This is an exploratory run of the proposed corrected analysis on one participant, not an independent replication of the historical analysis, and not a group-level result.

## Source and run

- OpenNeuro ds005620 v1.0.0: Bajwa, Nilsen, Skukies, Aamodt, Ernst, Storm and Juel, *A repeated awakening study exploring the capacity of complexity measures to capture dreaming during propofol sedation*, DOI 10.18112/openneuro.ds005620.v1.0.0. Dataset license CC0, confirmed in the tagged dataset description.
- All nine BrainVision files for participant 1010 matched the SHA-256 and byte counts in the original version's git-annex manifest.
- 65 acquisition channels, 5000 Hz, 1,500,001 samples in each awake recording, 300,001 samples in sedation. All five study channels loaded successfully as EEG, in volts. Recorded event marker description: Stimulus/S 1. EEG reference and grounding are recorded as n/a in the awake EO source JSON; do not assume a known reference.
- Proposed preprocessing: FIR 0.1–30 Hz, resampling to 250 Hz, centered 60 s for awake at 120–180 s, first 60 s for SED. No explicit artifact rejection, EOG correction, or new referencing. The segment definition and entropy/scaling methods are provisional.
- 75 feature-table rows produced (3 conditions × 5 channels × 5 broadband/band entries). Welch, DWT, and Morlet plots were regenerated on the pilot. DWT frequency labels are nominal dyadic ranges, not conventional EEG band boundaries; CWT excerpts have edge effects and separate display scales.
- Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, MNE 1.13.2; PyWavelets reported 1.8.0 at import, while package metadata reported 1.10.0 (resolve this discrepancy before a final lockfile). 14 repository tests passed and the private workbook rebuild test skipped. No group-level inference yet.

## Historical comparison

Mean amplitude-histogram Shannon entropy across the five channels (bits; descriptive for this one subject):

| Condition | Archived | Proposed pipeline |
|---|---:|---:|
| EO | 3.497 | 3.925 |
| EC | 6.063 | 5.354 |
| SED | 5.529 | 4.215 |

The ordering EO < SED < EC is retained in this one participant, but the magnitudes differ, as expected when segment selection, filtering/sampling, and histogram edges change. **This is not evidence that the original values have been reproduced or are attributable to sedation alone.** The new entropy is amplitude-histogram entropy, not an entropy rate or a direct measure of consciousness.

## Quality-control findings

The centered 5-second EEG excerpt shows simultaneous sharp transients around −300 µV in the eyes-open channels. The five-channel trace similarity is substantial in the awake conditions. The following are median Pearson correlations in the full preprocessed 60-second segments (not statistical inference or a validated rejection threshold):

| Condition | EEG channel-pair r | EEG–VEOG r | EEG–HEOG r | EEG–EMG r | % samples all 5 abs > 150 µV |
|---|---:|---:|---:|---:|---:|
| EO | 0.9881 | 0.9690 | 0.6127 | -0.0405 | 3.753 |
| EC | 0.9936 | 0.9105 | 0.3058 | 0.1472 | 0.000 |
| SED | 0.7424 | 0.3151 | 0.2251 | 0.0648 | 0.000 |

These checks suggest substantial ocular/common-mode contamination or a reference-related effect in awake recordings; they do **not** establish its cause. Channels labeled VEOG/HEOG/EMG in the source channels table are marked EEG there; verify the experimental montage and auxiliary-channel meaning before using them for correction. A broadband mean R/S slope of 1.001 in EC also illustrates why high fit R² alone does not validate a Hurst interpretation.

## Gate before cohort-wide analysis

1. Inspect the full montage, EOG/EMG labels, reference and original acquisition/preprocessing protocol.
2. Define and document an outcome-independent QC and artifact strategy (including treatment of lost sedation time and comparable clean epochs).
3. Explore sensitivity to reference, segment boundaries, histogram range, and scaling windows. Compare the corrected pipeline with the untouched baseline. Do not choose settings to support the historical conclusion.
4. Only after the pilot methodology is agreed, process the full cohort and conduct paired subject-level statistical comparisons.

The pilot and diagnostic figures are generated locally with the README commands. Raw signals and generated exploratory result files remain excluded from Git.
