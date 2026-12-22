# Three-participant preprocessing validation pilot (22 December 2026)

**Exploratory method validation, not a population-level EEG or consciousness result.** The historical pipeline and tables are unchanged. The first three participants of the existing selected cohort (1010, 1033, 1046) were chosen by ID order; 1010 informed the QC rule and is not an independent validation case. The other two were assessed using that rule without choosing channels or windows to maximize entropy differences. All 27 BrainVision files (nine recordings) were verified against the version-pinned SHA-256 manifest; around 2.57 GB of raw EEG is local and ignored by Git.

## Fixed candidate protocol

1. Keep the previous 0.1–30 Hz FIR, resample to 250 Hz, use one continuous centered 60 s segment per condition. EO and EC start 120 s; SED starts 0 s in all three. Source awake files are longer than SED, so segment selection is still provisional.
2. Require both VEOG and HEOG, keep EMG separate when present (not regressed). The sed2 recording of 1046 has 64 channels without EMG; EO and EC have 65. The missing unused EMG does not prevent ocular regression; scalp montage remains 62. Do not synthesize a missing EMG or assume all recordings have the same auxiliary channels.
3. Before re-referencing, mark an electrode technically suspect if filtered peak-to-peak < 1 µV OR (filtered SD < 1 µV AND SD < 5% of the scalp median SD); use the union across states to exclude electrodes from the reference consistently. Large |robust log-RMS z| > 5 is advisory only, not automatic exclusion. Block candidate features if a target is technically flagged. These exploratory technical criteria are not a complete bad-channel detector.
4. Compare filter-only, recorded-scalp average (excluding technical flags), and average plus per-condition VEOG/HEOG linear regression. Use fixed, identical segments and target channels C3, C4, P3, P4 and Fz. A two-block train/test diagnostic quantifies transferred ocular-correlation attenuation. Fitted 60 s residuals are used only for sensitivity features; do not stitch test blocks together.
5. Compare fixed disjoint 5 s peak-to-peak screens at 100/150/200 µV on five targets and remaining scalp, plus pooled balanced AutoReject logs using the grid and seed from the [prior pilot](REFERENCE_REVIEW_1010.md). No interpolated features or automatically rejected epochs enter the reported metrics. A pass is not proof of clean EEG.
6. Entropy sensitivity: 50, 100, 200 bins with common edges per participant/channel pooled over three conditions and three variants. Also standardize each full 60 s signal to its own mean and SD, and pool common standardized edges for the same combinations. Estimate both features on the full minute and each contiguous 30 s half; halves use fixed full-segment edges and transforms. These are amplitude-histogram statistics, invariant to sample order, not temporal complexity or entropy rate. Standardization deliberately removes amplitude scale and cannot be described as a correction that preserves all physiologically relevant variance.
7. R/S and first-order DFA broadband slopes on the minute and halves using the same 0.25–5 s scaling range with 16 logarithmically spaced windows, at least four complete blocks per scale. Fit R² is exported; do not call every slope a Hurst exponent. This range differs from the earlier 0.25–10 s draft to make the duration sensitivity comparable. Band-specific scaling and PSD/wavelet regeneration remain subsequent work.

## Technical observations

| Participant | Technical exclusion from all three reference sets | Reason in sed2 |
|---|---|---|
| 1010 | CP1 | filtered SD 0.274 µV, raw peak-to-peak 5.0 µV |
| 1033 | none | no electrode meets the low-variance rule |
| 1046 | FCz | unfiltered signal constant at 16,383.5 µV; zero peak-to-peak |

No target channel meets the technical rule. FCz's constant value is suspicious (possible saturation or other acquisition failure; actual cause unknown). It varies in both awake recordings. Independent raw sample checks for CP1 and FCz confirm the anomalies predate filtering. Several frontal electrodes are advisory flags, plausibly affected by the unknown acquisition reference; do not remove them indiscriminately from the montage.

Ten-second representative trace excerpts show a common slow shift in awake EO of 1033 and shared excursions in 1046; the reference/ocular candidate attenuates these. This is limited visual QC, not manually annotated full-recording review. Median target-pair correlations decline with the candidate in all nine recordings, but this partly follows mathematically from reference and regression. The transferred two-block diagnostic decreases median absolute EEG–EOG correlation (averaged across both EOG channels) in all 18 held-out folds. Folds from the same participants/recordings are not independent observations. Removing correlated variance cannot establish that only ocular activity was removed.

## Amplitude-histogram entropy

Descriptive means across the five target electrodes (100 bins, 60 s, average + regression):

| Participant | EO (bits) | EC (bits) | SED (bits) | Standardized EO | Standardized EC | Standardized SED |
|---|---:|---:|---:|---:|---:|---:|
| 1010 | 1.980 | 1.770 | 3.150 | 5.205 | 5.207 | 5.193 |
| 1033 | 3.104 | 3.122 | 3.597 | 5.145 | 5.137 | 5.140 |
| 1046 | 2.639 | 2.707 | 3.947 | 4.279 | 4.275 | 4.291 |

SED has the highest amplitude-histogram entropy in all three subjects for all three bin counts and all three 100-bin window lengths/positions. By contrast, the filter-only baseline orders differ (1010 EC highest, 1033 EO highest, 1046 SED highest). Within-subject maximum minus minimum condition entropy is 1.3805, 0.4933, 1.3075 bits for the three candidate amplitude distributions; after standardizing it is only 0.0145, 0.0085, 0.0168 bits. Near-convergence is also seen at 50 and 200 bins. This supports strong sensitivity to amplitude scale in this pilot, not a conclusion that neuronal complexity is either unchanged or altered by sedation. Common edges are participant-specific, so do not compare absolute standardized entropy between participants as a physiological effect. The full-minute fit and half-block transform are not independent.

Broadband R/S slope means at the fixed new range:

| Participant | EO | EC | SED |
|---|---:|---:|---:|
| 1010 | 0.964 | 0.945 | 0.928 |
| 1033 | 0.875 | 0.866 | 0.942 |
| 1046 | 0.904 | 0.882 | 0.961 |

DFA slope means: 1010 (1.182, 1.117, 1.145); 1033 (0.986, 0.989, 1.127); 1046 (1.048, 0.980, 1.114). R/S and DFA describe different estimators; their condition differences are not uniform across subjects. First/last-half outputs retain the change in scaling range and fit R² for audit. Need band-specific analysis and sensitivity to nonstationarity and estimator choices before interpreting these slopes.

## Residual artifact selection: critical limitation

At 150 µV after average plus EOG, all 108 target-set windows (12 × 9 recordings) pass. Across the remaining scalp electrodes, SED passes 12/12, 10/12 and 7/12 windows respectively (longest fully passing scalp runs 60, 30, 25 s). The 150 µV rule is merely illustrative. AutoReject instead produces the following rejected epochs:

| Participant | EO | EC | SED | SED accepted with all five targets unflagged |
|---|---:|---:|---:|---:|
| 1010 | 0/12 | 0/12 | 12/12 | 0/12 |
| 1033 | 0/12 | 0/12 | 1/12 | 3/12 |
| 1046 | 0/12 | 1/12 | 12/12 | 0/12 |

The learned pooled rejection rule disproportionately removes sedated data and does not yield matched continuous segments. Do **not** adopt it as the primary condition-comparison filter. Thresholds and labels may reflect physiological amplitude differences, residual artifacts or both. A broad target-only amplitude rule may miss subtler artifacts and must not be used to declare all epochs clean. Further manual/channel-level QC, artifact annotations and a validated, pre-specified continuous-window policy are required before cohort inference. Never concatenate separated windows for scaling.

## Reproduce

```bash
python -m pip install -e '.[eeg,qc]'
python scripts/acquire_data.py --subjects 1010 1033 1046
python scripts/acquire_data.py --subjects 1010 1033 1046 --verify-only
python scripts/validation_pilot.py --data-root data/raw --subjects 1010 1033 1046 --out results/new/validation-pilot-v1
for id in 1010 1033 1046; do
  python scripts/autoreject_review.py --cache results/new/validation-pilot-v1/sub-$id/full_scalp_segments.npz --out results/new/validation-pilot-v1/sub-$id/autoreject
done
python scripts/summarize_validation.py --root results/new/validation-pilot-v1 --out results/new/validation-pilot-summary-v1
python scripts/verify_flagged_channels.py --data-root data/raw --qc-root results/new/validation-pilot-v1 --out results/new/validation-pilot-summary-v1/raw_flags.csv
python -m unittest discover -s tests -v
```

Use fresh output directories. Subject-level summaries show condition means across five electrodes as descriptive summaries, not five independent participants. The scripts report QC, held-out correlations, epoch masks, 405 entropy sensitivity rows and 135 broadband scaling rows per completed subject, metadata, and local waveform plots/cache. All machine-generated pilot signals and intermediate files remain local. Tests: 24 passed, one skipped (original private workbook absent). Versions as in [the previous review](REFERENCE_REVIEW_1010.md).

## Next gate

Candidate technical QC + recorded-scalp average + regression is now implemented and tested on three participants. It is **not** a validated final artifact protocol. Before processing the remaining seven, (1) review residual artifacts and condition-specific waveform/PSD patterns, (2) define admissible equal continuous-window rules independently of the outcome, (3) supplement amplitude entropy with a temporal metric (e.g., permutation entropy, selected embedding parameters and synthetic tests) and separate amplitude/spectral features, (4) predefine participant-level paired inference and multiple-comparison handling. Maintain earlier variants and report missingness. No cohort effect or claim about consciousness is supported by this pilot.
