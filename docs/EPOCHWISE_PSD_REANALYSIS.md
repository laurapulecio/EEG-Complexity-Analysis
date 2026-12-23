# Epoch-wise spectral reanalysis — 23 December 2026

## Frozen analysis plan (written before calculating spectral outcomes)

This is an exploratory branch, **not** an exact reconstruction of the historical spreadsheet or a final validated cohort. Use only the previously published `frozen_previous` reference/OLS QC selection manifest in [awake-context results](../results/awake_context/epochwise_spectral_feasibility.csv). No selection by spectral expectations, no new electrode exclusions, no 1071 alternate-reference substitution. All candidates still require independent visual/manual QC.

- Main descriptive comparison: exactly four passing **nonoverlapping 5 s epochs per state** per participant (20 s total per state), nearest-center deterministic selection already established. EO, EC, SED. Expected subjects: 1010, 1033, 1046, 1057, 1060, 1067.
- Stricter sensitivity: the same count from the buffered/outside-center-awake mask; expected five (exclude 1057). Also compare on the same five subjects under both policies, distinguishing changed sample from changed epoch selection. Six epochs (30 s cumulative) as the predetermined secondary availability sensitivity, not a replacement of the four-epoch analysis.
- Re-download/verify the selected-source triplets against their SHA-256 manifest. Recompute the previous full-recording FIR 0.1–30 Hz / 250 Hz filtering, native-rate guards, original reference exclusions and center-trained, condition-specific balanced OLS. Reproduce the saved center/run summaries, expanded eligibility counts and **exact epoch starts** before calculating any PSD. Hold on mismatch; no fallback selection. Store only derived spectra/summary statistics and quality provenance in Git; never waveform samples.
- Independently detrend and taper each 5 s epoch (periodic Hann, constant detrend, one-sided density, fs=250 Hz, nperseg=nfft=1250). Each epoch yields one modified periodogram with bin spacing 0.2 Hz; average these **in linear V²/Hz**, equally within subject, condition and electrode. This is a Welch-style averaging across accepted separate epochs, not concatenation or a claim of independent time samples. Use a 2 s Welch window (50% overlap, nfft=500, 0.5 Hz bin spacing) as a secondary estimator sensitivity; four windows per epoch, each epoch still weighted equally. No padding or filtering of stitched traces.
- Integrate the mean PSD with trapezoidal interpolation at the exact band boundaries: delta 0.5–4 Hz, theta 4–8, alpha 8–12, beta 13–30; retain the historical 12–13 Hz gap separately. Denominator for relative band power is total 0.5–30 Hz. Convert absolute power to µV² and density to µV²/Hz (multiply V² by 10^12); relative power as percent. Average epoch spectra before deriving relative power (ratio of sums), never average logarithms before estimating density.
- Retain separate C3, C4, P3, P4 and Fz results. For descriptive cohort summaries, average the five electrode-level band powers or relative percentages within each condition for each participant (equal channel weight), then calculate participant median and IQR. For PSD illustrations, take the linear five-channel mean per participant, then median and IQR across participants. No pseudo-replication: participants—not epochs, frequencies or electrodes—are units of analysis. Describe paired changes using per-participant differences, not differences of cohort medians. No p-value or population-level conclusion in this pilot.
- Quantization and frequency resolution do not guarantee reliable estimation in short epochs; the lower delta band, band-limited FIR transition and different temporal locations require particular caution. Sedation correction can overlap training; even the stricter awake windows do not constitute independent validation of the entire pipeline. PSD does not estimate entropy or Hurst. Cohort effects remain unvalidated; no claim about consciousness/clinical use.

## Reproduction and verified sample

All 54 selected source files (18 complete recordings) matched SHA-256. All six participants reproduced the published central and extended condition QC summaries, eligible counts, exact four-/six-epoch starts and residual-amplitude calculations. Main: 6 participants × 3 conditions × 4 epochs = 72 separate epochs and 360 electrode-epoch observations; strict: 5 × 3 × 4 = 60 epochs / 300 electrode-epoch observations. These are **not** independent statistical sample sizes. The stricter policy omits 1057. Six-epoch sensitivity: 4 participants expanded (1010, 1033, 1046, 1067) and 3 stricter (1010, 1033, 1067). No alternate-reference substitution for 1071. All strict awake epochs are outside the central training excerpt; SED still may overlap fitting data. The ledger records training overlap, power-partition checks, and maximum residual scalp amplitude for every selected epoch.

## Results (exploratory)

All summary values below are medians across participants, after averaging each participant's five target-channel values. As medians taken separately by band, the percentages need not sum to 100%; the per-channel powers cover the full 0.5–30 Hz denominator including 12–13 Hz.

**Main: 4 × 5 s, full-epoch Hann density (N=6)**

| Band | EO relative % | EC relative % | SED relative % | EO absolute µV² | EC absolute µV² | SED absolute µV² |
|---|---:|---:|---:|---:|---:|---:|
| Delta | 45.63 | 36.93 | 77.33 | 3.77 | 4.81 | 81.04 |
| Theta | 14.58 | 15.00 | 5.52 | 2.10 | 2.02 | 4.14 |
| Alpha | 19.90 | 31.34 | 7.01 | 2.98 | 4.42 | 5.61 |
| Beta | 14.17 | 12.08 | 7.42 | 1.48 | 1.42 | 4.97 |

**Stricter: 4 × 5 s, full-epoch Hann density (N=5)**

| Band | EO relative % | EC relative % | SED relative % | EO absolute µV² | EC absolute µV² | SED absolute µV² |
|---|---:|---:|---:|---:|---:|---:|
| Delta | 34.81 | 40.06 | 75.20 | 3.03 | 4.23 | 43.34 |
| Theta | 13.99 | 13.57 | 7.45 | 1.57 | 1.49 | 4.19 |
| Alpha | 26.44 | 24.40 | 9.34 | 2.16 | 2.18 | 6.10 |
| Beta | 15.08 | 10.68 | 9.33 | 1.35 | 1.24 | 5.24 |

### Paired descriptive effects and sensitivity

- SED minus EO within each participant: relative delta increases in 6/6 expanded participants (median +31.41 percentage points); 5/5 stricter participants (+27.44 pp). In the same five subjects on expanded epochs, median +26.04 pp. Median absolute delta SED/EO log-power ratio = +11.23 dB expanded and +9.94 dB stricter.
- This direction is retained when estimating within-epoch Welch spectra using 2 s windows (expanded 6/6, +28.43 pp; stricter 5/5, +26.12 pp), and under the 6-epoch budget (expanded 4/4, +25.37 pp; stricter 3/3, +21.73 pp, using 5 s windows). These are overlapping sensitivity datasets, not independent confirmations.
- SED relative alpha falls in all included main and strict subjects (median paired change −13.94 and −17.10 pp respectively), while median paired **absolute** alpha changes are positive (+5.99 and +6.23 dB). A smaller relative share is not an absolute decrease; the spectral denominator changes appreciably.
- EO versus EC is less stable across subjects and policies. The median paired EC minus EO relative alpha is +3.50 pp in expanded (4/6 positive), +0.19 pp in the expanded matched-five subset (3/5 positive), and +4.40 pp under the strict mask (3/5 positive). Do not infer a reliable individual or population effect from differences of condition medians.

### Visual review and limitations

Rendered and checked both vector summary figures, including common y-scales across the two policy rows for every band. Overview inspection of the selected expanded SED plots (all six participants, five target channels and filtered EOG; 24 epochs total) shows slow excursions alongside faster activity. It is not an independent native-waveform expert review, and the source of slow activity cannot be established from the PSD. This is particularly important for delta: very large low-frequency power can reflect physiology, residual eye/movement or electrode drift, preprocessing effects, or a mixture. All selection policies and artifact screens were frozen before inspecting spectra; no post-outcome pruning was done. Full review of the selected awake and strict waveforms and robustness to residual slow artifacts remain necessary. The very short windows limit low-frequency resolution and the results do not validate original entropy/Hurst, establish a causal propofol effect, or prove a population effect.

**Follow-up:** the [epoch-wise Shannon reanalysis](EPOCHWISE_SHANNON_REANALYSIS.md) reconstructs these exact epochs and verifies broadband spectral-power parity before calculating entropy.

## Reproduce

Use the reference dependency versions and source manifest already in the repository. The script verifies source triplets individually, recomputes QC and fails instead of substituting subjects/epochs when the previous manifest disagrees.

```bash
python -m pip install -r requirements-reference.txt
python -m pip install --no-deps -e .
python scripts/acquire_data.py --subjects 1010 1033 1046 1057 1060 1067
python scripts/recalculate_epochwise_psd.py --out results/new/epochwise-psd-v1
python scripts/summarize_epochwise_psd.py --root results/new/epochwise-psd-v1 --out results/new/epochwise-psd-summary-v1
python -m unittest discover -s tests -v
```

Optional batches can use `--subjects` restricted to the frozen main cohort, writing separate fresh subject directories under the same root. A summary refuses partial/mismatched cohorts. The local ignored tree contains detailed electrode spectra averaged across selected epochs, per-epoch band powers, waveforms **as local review figures only**, and per-subject QC logs; no raw EEG waveform is committed. The Git-tracked [epochwise PSD results](../results/epochwise_psd/) contain participant/electrode band powers, source/selection audit, median/IQR curves for the 4-epoch 5 s estimator, and paired change summaries for both estimators and budgets. The full Nyquist frequency grid and separate-epoch spectra can be regenerated in memory using the implementation. The actual local `channel_psd.csv` contains averaged channel spectra at 0–31 Hz; `epoch_band_power.csv` retains separate-epoch band values (the full individual epoch density arrays are computed in memory, not persisted). Group figures: [PSD curves](../results/epochwise_psd/epochwise_psd.svg), [paired band powers](../results/epochwise_psd/paired_relative_band_power.svg). Test suite: 68 executed, 67 passed, one skipped (private historical workbook).
