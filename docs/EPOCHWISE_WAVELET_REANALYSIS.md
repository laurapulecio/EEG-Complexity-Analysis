# Epoch-wise DWT and CWT reanalysis — 23 December 2026

## Analysis plan fixed before wavelet outcomes

Use the exact previously frozen revised-OLS cohort and epoch selections from the [PSD](EPOCHWISE_PSD_REANALYSIS.md) and [Shannon](EPOCHWISE_SHANNON_REANALYSIS.md) checkpoints. Main: six participants, four complete, nonoverlapping 5 s epochs per state; stricter: five, same count, awake epochs outside the training excerpt; six-epoch budget sensitivity (four/three) and expanded matched-strict subsets. No new exclusions or 1071 reference substitution. Verify 54 source files, regenerate the existing QC summaries and starts, check the saved selection audit and every selected channel's 5 s-window 0.5–30 Hz broadband PSD power before deriving wavelets. Use full-recording 0.1–30 Hz FIR then 250 Hz, five target channels. **Never concatenate separate epochs or transform a stitched trace.** Each epoch is transformed independently.

### Discrete wavelet transform (db2)

- Symmetric extension and correct coefficient order as in [20 s pilot](SPECTRAL_WAVELET_PILOT.md). Fixed six-level decomposition (A6, D6…D1) primary; five levels as boundary-sensitivity branch. For each epoch, reconstruct exact length by isolating each coefficient array; verify the sum of all reconstructed components equals the input to numerical precision. Retain nominal dyadic bounds, not exact EEG band labels. Component A6 includes very low-frequency variation and is not delta; upper details may contain only filter residuals.
- At fs=250 Hz, n=1250, use the prior conservative common analysis+synthesis trimming heuristic 2*(filter length−1)*(2^level−1) at **each** edge. db2 level 6 leaves 494 samples (1.976 s); level 5 leaves 878 (3.512 s). Level 7+ has no such core, so not used on these epochs. The approximation is not evidence of resolved long periods.
- Report component RMS over full and common-core samples (µV). Average component mean squares equally over accepted epochs and then take square root separately for each subject/channel/condition. Average five channel RMS values per participant, then summarize median/IQR across participants and paired differences. RMS components are not additive PSD band powers. Do not rename D4 as delta, D3 as theta, etc.; report its true nominal bounds. Compare five-level and six-level common details and full/core estimates, not approximation labels across levels.

### Continuous wavelet transform (complex Morlet)

- Same cmor1.5-1.0, PyWavelets scale/frequency mapping and FFT convolution as earlier. 64 log-spaced frequencies 0.5–30 Hz plus exact anchor frequencies 2, 6, 10, 20 Hz. Retain actual frequencies; scale-normalized intensity |W|²/scale (µV²), **not** calibrated PSD density or Welch band power. Report fixed anchors and full supported curves; do not call an intensity ratio a band-power percentage.
- Use the prior edge envelope mask ceil(k*sqrt(1.5)*scale) samples at each end (k=3 primary, k=2 sensitivity). Additionally require at least two cycles within the remaining interior for a valid frequency. This is a conservative operational support rule, not a proven cone of influence. Exclude unsupported frequencies explicitly, leave missing values rather than zeros or extrapolation; report the frequency-specific retained samples/cycles.
- Average intensity over valid samples within each epoch, then equally over epochs and electrodes for each subject and state; cohort median/IQR and paired log10 intensity ratios at the fixed anchor frequencies, only where supported. Do not treat frequencies, electrodes or epochs as independent subjects. Primary median global intensity spectra use the 3-envelope and four-epoch budget. Time-frequency illustration: average each valid 25-sample (0.1 s) bin only when the whole bin is in the valid core; equal epoch/channel means within participant then participant median. Mask unsupported edges; plot all conditions with common color limits. Within-epoch time has no event alignment across separate epochs or participants and the figure is descriptive, not event-locked activity.
- All calculations exploratory, no p-values, independent expert artifact certification or inference about consciousness. Spectral, amplitude and temporal measures answer different questions. Hurst and long-range dependence remain unvalidated and are not recalculated on short, disconnected segments. No actual waveforms, coefficient time courses or individual scalograms uploaded; only aggregate derived data, source verification and reproducible code.

## Reproduction checks and results

All six participants independently passed the source checks (54 files, 18 recordings), frozen QC/epoch audit and all 270 broadband PSD channel parity comparisons. There were 745 unique electrode-epochs, reused rather than recomputed when policies overlap. All 1,490 DWT reconstructions (two levels per trace) matched the filtered epoch; maximum absolute error was 1.09 × 10⁻¹³ µV. All grid completeness, nominal band bounds, support and aggregation checks passed. The primary CWT mask admits 47 of 68 frequencies (1.957434–30 Hz); k=2 admits 52 (1.414373–30 Hz). Frequencies below these thresholds are not estimated. A 0.5 Hz target cannot be resolved with these accepted short epochs.

### Paired CWT results (descriptive)

Median of participant-specific log10(SED/EO) intensities, back-transformed to ratios for this table. The participants' five electrodes and four epochs per state are averaged first. Counts refer to participants whose SED intensity exceeds EO at each anchor, not numbers of epochs or channels.

| Frequency | Expanded (N=6) median ratio | Higher SED | Stricter (N=5) median ratio | Higher SED |
|---|---:|---:|---:|---:|
| 2 Hz | 7.48 | 6/6 | 10.48 | 5/5 |
| 6 Hz | 2.79 | 6/6 | 2.85 | 5/5 |
| 10 Hz | 4.52 | 5/6 | 3.03 | 3/5 |
| 20 Hz | 2.16 | 6/6 | 2.24 | 4/5 |

These are intensity ratios of fixed Morlet scales, not Welch band powers, cross-frequency percentages or causal physiological effects. The 2 Hz result is close to the lower operational support limit. The 10 Hz direction is less consistent under stricter context selection. Both mask thresholds, six-epoch alternatives and same-participant policy subsets are supplied in the CSV summaries.

### DWT results

In the expanded sample, the median paired SED minus EO core RMS change is +1.72 µV in D6 (nominal 1.95–3.91 Hz) and +8.48 µV in A6 (0–1.95 Hz); both directions were positive in all six participants. In the stricter sample the corresponding medians are +1.61 and +5.33 µV (5/5). The A6 RMS reflects low-frequency signal variation, **not resolved oscillatory power**: the common core is under 2 s and very slow artifacts or trend may contribute. D3 (15.625–31.25 Hz) and higher details cross or exceed the acquisition analysis passband; they are not separately interpreted as EEG beta/gamma. Results for both DWT levels and both full/core estimates are retained.

Figures: [db2 RMS](../results/epochwise_wavelets/dwt_component_rms.svg), [global Morlet intensity](../results/epochwise_wavelets/cwt_global_intensity.svg), [aggregate time-frequency illustration](../results/epochwise_wavelets/cwt_time_frequency.svg). EO, EC and SED are displayed with common scales across states. These exploratory differences may reflect amplitude changes, selection, residual artifacts or reference effects; no consciousness, anesthesia-depth or long-memory inference is supported.

## Reproduce

From the repository root in the reference environment with the EEG dependencies installed:

```bash
python scripts/acquire_data.py --subjects 1010 1033 1046 1057 1060 1067
python scripts/acquire_data.py --subjects 1010 1033 1046 1057 1060 1067 --verify-only
python scripts/recalculate_epochwise_wavelets.py --out results/new/epochwise-wavelets-v1
python scripts/summarize_epochwise_wavelets.py --root results/new/epochwise-wavelets-v1 --out results/new/epochwise-wavelet-summary
python -m unittest discover -s tests -v
```

Run in fresh output directories or choose different names; the repository's frozen QC and PSD tables are required inputs. The scripts refuse to overwrite an existing subject/summary output. Per-electrode diagnostic tables and subject-level time-frequency intermediates stay in ignored local output. The committed summaries include participant DWT RMS, participant CWT anchors, cohort medians/IQR and paired differences/log ratios, operational support, exact selection, verification and PSD parity; the aggregate figure does not contain single-subject waveforms. Numerical CSV values are written to ten significant digits; compare values with tolerance, not SVG byte identity. The reference suite ran 77 tests: 76 passed, one skipped because the original private workbook archive is unavailable in this copy. No new independent expert validation of artifacts or statistical protocol is implied.
