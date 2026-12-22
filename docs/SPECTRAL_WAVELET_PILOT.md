# Matched spectral and wavelet pilot (22 December 2026)

**Exploratory reanalysis, not a replacement of the historical results or a final cohort protocol.** Following the [ICA and ordinal pilot](ICA_AND_ORDINAL_PILOT.md), use the exact same revised-OLS guarded 20 s excerpts for every feature and preprocessing comparison. No feature is used to select an excerpt or exclude a subject.

| Subject | Matched interval relative to pilot minute | Variants |
|---|---|---|
| 1010 | Unavailable | No guarded matched 20 s excerpt; retained in availability record |
| 1033 | 5–25 s | Filter-only, recorded scalp average, revised OLS |
| 1046 | 40–60 s | Filter-only, recorded scalp average, revised OLS, ICA |

All variants use the same time samples at 250 Hz, C3/C4/P3/P4/Fz and EO/EC/SED (sed2). The filter-only and recorded-average variants are **unguarded** sensitivity signals, not candidate clean data; ICA is used only when its own guard confirms the identical interval. The recorded-average and ocular-corrected variants use the previously defined active reference set (FCz and provisionally Iz omitted for 1046). No additional exclusions have been made. No pilot participant has a guarded matched 30 s excerpt. Passing the 20 s guard does not prove artifact-free EEG or neural-signal preservation.

## 1. Welch PSD

Use one-sided mean Welch PSD on volts, periodic Hann taper, 50% overlap, per-window constant detrend, no zero padding, density scaling. Main comparison: four-second windows (1000 samples, nine overlapping windows in 20 s, 0.25 Hz grid spacing; taper broadens frequency resolution). Sensitivities: two seconds (19 windows, 0.5 Hz spacing), five seconds (seven windows, 0.2 Hz), and four-second Welch on each 10 s half (four windows per half).

Integrate PSD by trapezoids with interpolated exact band endpoints, convert V² to µV² and V²/Hz to µV²/Hz. Delta 0.5–4, theta 4–8, alpha 8–12, beta 13–30 Hz retain historical definitions. Include 12–13 Hz as a separate residual band; the relative-power denominator is the complete 0.5–30 Hz interval. Report the mean of five channel-level powers and separately the mean of five channel-level percentages (not the ratio of averaged powers). Do not treat electrodes or overlapping Welch segments as independent observations. Filter response and short-window detrending affect low-frequency power.

[Welch documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html).

| Subject | State | Delta (%) | Theta (%) | Alpha (%) | 12–13 Hz (%) | Beta (%) | Total (µV²) |
|---|---|---:|---:|---:|---:|---:|---:|
| 1033 | EO | 26.4 | 11.1 | 45.0 | 1.4 | 16.1 | 10.02 |
| 1033 | EC | 28.4 | 16.4 | 42.6 | 1.3 | 11.3 | 10.81 |
| 1033 | SED | 47.2 | 19.9 | 12.9 | 7.7 | 12.3 | 18.70 |
| 1046 | EO | 38.3 | 22.5 | 22.2 | 2.0 | 15.0 | 7.81 |
| 1046 | EC | 15.2 | 9.7 | 62.9 | 2.0 | 10.2 | 26.75 |
| 1046 | SED | 40.1 | 11.8 | 20.6 | 10.1 | 17.4 | 74.19 |

The revised-OLS SED excerpts have higher relative delta versus EC and EO, lower relative alpha versus EC and higher total power versus both wake conditions for both subjects. EO–SED delta separation is small in 1046. Across 2/4/5 s Welch settings, SED delta is 46.4–47.3% (1033) and 40.1–40.3% (1046); the descriptive SED–EC direction is unchanged. EC alpha from first to last 10 s changes from 35.9% to 46.7% (1033) and 50.5% to 66.0% (1046); short excerpts are not stationary replicates.

Preprocessing sensitivity is substantial. For 1033 EO, total power changes from 256.74 (filter-only) to 15.11 (recorded average) to 10.02 µV² (OLS). For 1046 SED, it changes from 406.65 to 114.36 to 74.19 µV² (OLS) or 106.32 µV² (ICA). For 1046 ICA, relative delta is 38.6% EO, 15.5% EC, 34.6% SED: the SED–EC direction remains, but SED–EO reverses. Thus these data neither prove a sedation effect nor establish that the OLS correction preserves neural power.

![Welch PSD and relative band-power pilot](../figures/pilot_spectral/psd_ols_summary.png)

## 2. DWT

Use db2 with eight levels and symmetric extension, reconstruct exact-length single components by keeping their own coefficient array and zeroing all other arrays. Correct PyWavelets order is A8, D8, ..., D1. Sum reconstruction was checked for every trace (maximum error 1.36e-13 µV). Report each component's RMS over the full excerpt and over a common core. The support-based trimming heuristic uses 2*(filter length−1)*(2^8−1) = 1530 samples (6.12 s) at each edge, leaving only 1940 samples (7.76 s). Report core explicitly; RMS values are not additive band powers.

| Component | Nominal ideal interval (Hz), fs = 250 Hz |
|---|---|
| A8 | 0–0.4883 |
| D8 | 0.4883–0.9766 |
| D7 | 0.9766–1.9531 |
| D6 | 1.9531–3.9063 |
| D5 | 3.9063–7.8125 |
| D4 | 7.8125–15.625 |
| D3 | 15.625–31.25 |
| D2 | 31.25–62.5 |
| D1 | 62.5–125 |

These are nominal dyadic intervals (not brick-wall passbands). The approximation A8 has the largest mean core component RMS in both SED examples; this is below the primary PSD band's lower limit and may include residual drift, filter transition, or other low-frequency variation. Do not call A8 delta or infer physiology from it.

[PyWavelets coefficient ordering and reconstruction](https://pywavelets.readthedocs.io/en/latest/ref/dwt-discrete-wavelet-transform.html).

## 3. CWT

Use explicit complex Morlet cmor1.5-1.0, 64 log-spaced target frequencies 0.5–30 Hz, scale from frequency2scale with normalized frequency f/fs, verify returned frequencies, FFT convolution. Display scale-normalized coefficient intensity |W|²/scale (µV²), **not** calibrated spectral density or equivalent Welch band power.

For each frequency mask the first and last ceil(k * sqrt(1.5) * scale) samples, with k=3 primary and k=2 sensitivity. This is a conservative envelope heuristic, not an exact validated cone of influence. At 0.5 Hz the k=3 mask retains 26.48% (5.296 s); at high frequencies much more is retained. Global intensities are means over the retained samples, so frequency-dependent effective time support must be considered. Per-subject C4/P4 scalograms use a shared within-subject color scale and show masked edges; waveform/individual trace plots remain local.

In the revised-OLS mean global masked intensity, grid maxima are around 9.31/9.31/12.08 Hz (EO/EC/SED) for 1033 and 9.94/10.61/12.08 Hz for 1046. These are descriptive grid maxima of a wavelet intensity estimator, not precise physiological peak-frequency estimates.

[PyWavelets CWT scale mapping](https://pywavelets.readthedocs.io/en/latest/ref/cwt.html).

![Morlet global intensity and db2 component RMS](../figures/pilot_spectral/wavelet_ols_summary.png)

## 4. Historical reconciliation

The archived source script uses 1024-sample Welch windows on 5000 Hz EEG (approximately 4.88 Hz bin spacing). That cannot adequately separate the manuscript's narrow low-frequency bands. The original Morlet code manually replaces returned frequencies with fs/(6*scale) and does not fully specify the complex Morlet parameters. Its scale labels cannot be carried forward unverified. The manuscript assigns D4 to delta, D3 to theta, D2 to alpha and D1 to beta, but nominal D_j bounds are fs/2^(j+1) to fs/2^j; even at 250 Hz D4 is 7.81–15.63 Hz, not delta, and at 5000 Hz it is 156.25–312.5 Hz. The script also selects coefficients by an index inconsistent with wavedec ordering and interpolates upcoef output. These issues motivate the corrected implementation rather than a retroactive relabeling of the saved figures.

The manuscript describes lower sedation amplitude and higher beta for EO. Here, both guarded subjects show higher SED total power, and the beta percentage ordering differs by subject. This is a qualitative contrast between different data, preprocessing and window selections, **not** a numerical replication or a refutation of the historic result. Subject 1010, for which archived plots exist, has no comparable guarded interval under this pilot. Numeric historical PSDs were not recovered. Keep all historical outputs unchanged; do not mix them with these newly computed estimates.

## 5. Reproduce and verify

After regenerating the prerequisite outputs in [ICA and ordinal pilot](ICA_AND_ORDINAL_PILOT.md):

```bash
python -m pip install -e '.[eeg,qc,ica]'
python scripts/spectral_wavelet_pilot.py --pre-root results/new/pre-ica-v1 --ols-root results/new/revised-ols-v1 --ica-root results/new/ica-pilot-v1 --subjects 1010 1033 1046 --out results/new/spectral-wavelet-pilot-v1
python -m unittest discover -s tests -v
```

This run analyzed 105 channel-condition-method traces; 525 Welch estimates (59,325 retained PSD bins), 3150 band-power records, 945 DWT component records, 6720 CWT frequency records and 105 reconstruction checks. The run manifest records the parameters. Source data and per-trace derivative outputs stay local under ignored directories. The [primary 4 s aggregate band summary](../results/pilot_spectral/band_summary.csv) contains 126 rows averaged over five channels; the two committed figures likewise show only aggregate spectra/intensities/RMS, not individual samples. Copy the generated summary figures into the committed figure directory if reproducing this checkpoint; extract rows window=full20 and welch_seconds=4 from band_summary.csv for the committed aggregate CSV (8 significant digits). These are descriptive pilot artifacts only.

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, matplotlib 3.10.8, PyWavelets 1.8.0, MNE 1.13.2. 39 tests pass; the private historical workbook test skips. Tests check known sinusoidal power/resolution, integration and band closure, exact DWT reconstruction and correct labels, and Morlet frequency mapping/masks. Dependencies are not fully locked.

## 6. Next gate

Reassess scaling/Hurst-like estimates on the matched windows using explicit time-scale ranges, stationarity and synthetic controls; do not infer long-memory behavior from 20 s alone. Before full-cohort inference, independently validate quality and ocular-signal preservation, determine duration/missingness and a primary feature set, and run the ten-participant protocol. No p-values, participant rankings or consciousness mechanism claims from this pilot.
