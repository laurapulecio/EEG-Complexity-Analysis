# Finite-scale R/S, DFA and Higuchi diagnostics (22 December 2026)

**Exploratory method study, not a validated estimate of H or long-range temporal correlations (LRTC).** Reuse exactly the [matched spectral pilot](SPECTRAL_WAVELET_PILOT.md) intervals: 1033 5–25 s; 1046 40–60 s relative to pilot minute. Same 250 Hz and C3/C4/P3/P4/Fz, three conditions EO/EC/SED. Subject 1010 remains unavailable, not permanently excluded. Filter-only and recorded-average variants are unguarded sensitivity comparisons on identical samples; ICA is included only for 1046 on its independently guarded identical interval. No new artifact exclusions, and no result-driven selection. No 30 s guarded matched interval was available.

## Why the historical method needs qualification

The original manuscript describes Higuchi, but the band script actually calculates log(R/S)/log(N) on one scale, with population standard deviation. A relationship R/S = C*N^H gives this ratio H + log(C)/log(N); the intercept has implicitly been fixed to zero. Different lengths, filter responses and signal types make the ratio hard to interpret. Higuchi estimates a graph dimension, not automatically H. D = 2−H is a model-specific relation for self-affine graphs such as fractional Brownian motion (fBm), not a universal conversion for band-limited EEG or fractional Gaussian noise (fGn). Nor is H universally a direct measure of neural synchrony or consciousness.

Preserve the historical one-scale ratio separately. The existing modular baseline and historical tables remain unchanged; the new pilot is an explicit independent method comparison. The original band script uses its historical MNE FIR and original recording lengths, whereas the new local band filters and trimmed segment length are different. Do not describe the new ratios as exact reproduction.

## Methods

- R/S: nonoverlapping complete blocks, cumulative sum of block deviations divided by sample SD, mean across blocks. DFA1: integrate the full demeaned signal, linearly detrend complete nonoverlapping blocks at each scale, RMS over residual samples. Fit log-statistic versus log(scale), allowing free intercept. Drop no scales silently; require >=5 valid blocks per scale. Report slope, R², scale bounds, actual block counts. A high R² on a narrow interval does not establish scale invariance.
- Three fixed log grids of ten rounded sample counts: 64–240 ms, approximately 0.25–1 s (62–250 samples), and 0.5–2 s (125–500 samples). The 0.5–2 s comparison is the prespecified descriptive primary range here; all are short and overlapping, none spans a decade. No slope is clipped to [0,1].
- Broadband: full 20 s, central 12 s, central 10 s, first 10 s and last 10 s. Do not concatenate discontinuous windows. Short-window sensitivity is not an independent replicate.
- Band waveform and its Hilbert magnitude envelope: Hamming FIR with order 2*ceil(fs/low), odd length, centered convolution (nominal half-amplitude cutoffs), FFT Hilbert magnitude. Delta/theta/alpha/beta as in historical definitions. Filter only within the matched 20 s; trim 4 s each edge for common core of 12 s (also 5 s trim as sensitivity). FIR half-support is at most 2 s for delta; Hilbert effects are nonlocal, so margin is a heuristic, not proof of independence from edges. Previous broadband preprocessing remains unchanged. Report local waveforms separately from envelope dynamics; the raw oscillations' alternating sign drives integrated fluctuations toward a plateau. As explained by [Hardstone et al. (2012)](https://doi.org/10.3389/fphys.2012.00450), filter controls and sufficiently long scales are critical for interpreting envelope DFA in EEG. Do not choose a long-memory fit range on these short excerpts.
- Higuchi: for each integer lag k, construct all k offset subseries; normalize their absolute-increment sums by (N−1)/(number of increments * k²), average over offsets, and regress log length on log(1/k). Test kmax=8,16,32,64 (32–256 ms at 250 Hz), starting at k=1. Report finite-scale graph dimension; not forced into [1,2]. Applied to broadband and band waveforms only, not envelope. Reference [Higuchi (1988)](https://doi.org/10.1016/0167-2789(88)90081-4).
- 24 independently generated fGn draws per H=.3,.5,.7, 5000 samples each, using positive circulant covariance embedding with autocovariance gamma(k) = (|k+1|^(2H) − 2|k|^(2H) + |k−1|^(2H))/2. Integrate each fGn to fBm for a corresponding graph control. Generate 24 additional white-noise 60 s series; compare central 20 s before/after a centered Hamming 0.1–30 Hz FIR (approximate bandwidth control, **not** exact MNE acquisition/processing), then perform the identical local band/envelope steps. Seed 20261222 with stable per-trial keys.
- For each of 30 OLS subject-condition-channel traces, generate 24 independently phase-randomized full-window surrogates (exact DFT magnitudes, preserve DC/real Nyquist) and 24 sample permutations (exact empirical amplitudes with destroyed order). Both before local feature filtering and trimming. Compute upper-range R/S and DFA1, Higuchi kmax=16 on waveforms; no p-values. A phase surrogate preserves the periodogram of the full excerpt, not necessarily its cropped spectrum or non-Gaussian distribution. Not IAAFT; no formal nonlinear-process null rejection. Means of channel-level surrogate medians and 10th/90th percentiles are descriptives, not participant confidence intervals or statistical thresholds.
- Every summary given per participant/condition is the arithmetic mean of the five channel-level feature values. The two participants, channels, repeated scales and surrogate draws are not interchangeable independent EEG observations.

## Synthetic calibration and filter controls

Median of 24 20 s draws at 250 Hz (R/S, DFA: 0.5–2 s; Higuchi kmax=16):

| Known H | fGn R/S slope | fGn DFA1 slope | fBm DFA1 slope (target H+1) | fBm Higuchi dimension (target 2−H) |
|---:|---:|---:|---:|---:|
| 0.3 | 0.362 | 0.317 | 1.287 | 1.702 |
| 0.5 | 0.544 | 0.506 | 1.511 | 1.498 |
| 0.7 | 0.720 | 0.688 | 1.657 | 1.295 |

DFA recovers the approximate target on unfiltered fGn, and Higuchi on fBm. R/S shows finite-scale bias (e.g. 0.362 vs 0.3). The fGn H=0.5 one-scale ratio median is 0.527, with 10th/90th percentile 0.495/0.562. Synthetic fBm R/S slopes near 1 rather than underlying H demonstrate the signal-model dependence. These are numerical controls, not biological validation.

![Synthetic recovery calibration](../figures/pilot_scaling/synthetic_calibration.png)

Median upper-range (0.5–2 s) DFA of approximately broadband-filtered white noise after local FIR and core trim:

| Band | Band waveform | Hilbert amplitude envelope |
|---|---:|---:|
| delta | 0.450 | 0.864 |
| theta | 0.015 | 0.755 |
| alpha | 0.005 | 0.669 |
| beta | 0.002 | 0.523 |

Delta envelope DFA at 64–240 ms is 1.887 and at 0.25–1 s is 1.216. These control values show why short-scale band slopes cannot be interpreted as memory, even for noise with no original long-range correlations.

## EEG observations (descriptive)

Revised OLS, full 20 s broadband; upper range 0.5–2 s:

| Subject | State | R/S slope | DFA1 slope | Higuchi (kmax=16) | Phase surrogate DFA median* |
|---|---|---:|---:|---:|---:|
| 1033 | EO | 0.872 | 0.985 | 1.391 | 0.941 |
| 1033 | EC | 0.827 | 0.933 | 1.341 | 0.937 |
| 1033 | SED | 0.959 | 1.181 | 1.401 | 1.162 |
| 1046 | EO | 0.859 | 0.985 | 1.438 | 1.009 |
| 1046 | EC | 0.844 | 0.926 | 1.383 | 0.974 |
| 1046 | SED | 0.952 | 1.126 | 1.435 | 1.122 |

*Mean of per-channel surrogate medians. Shuffled surrogates yield means 0.483–0.519 in all six states. Phase-randomized signals give similar upper-range slopes; the ordering cannot establish nonlinear dynamics or LRTC beyond spectral structure. For 1033 SED, the first/last 10 s DFA changes 1.046 to 1.303. At the short 64–240 ms scale, 1046 EO DFA is 0.973 vs SED 0.758, reversing the upper-scale ordering. For 1033 filter-only EO/EC/SED upper-range DFA is 1.124/1.366/1.074, reversing the corrected SED dominance. For 1046 SED OLS gives 1.126 vs ICA 1.055 and average reference 1.039. Higuchi estimates and ordering also change substantially with kmax. No final H or D is justified.

![Broadband scale sensitivity](../figures/pilot_scaling/broadband_scale_sensitivity.png)

In the central 12 s core, band waveform delta DFA upper range is 0.670/0.759/0.804 (EC/EO/SED) in 1033 and 0.644/0.613/0.782 in 1046; all other band waveform values are near zero (−0.001 to 0.024). Phase surrogates and filtered white noise exhibit a similar plateau at higher bands. For delta envelopes EO/EC/SED values are 0.920/0.779/0.955 (1033) and 0.904/0.832/1.031 (1046), while the filtered white-noise control median is 0.864. Alpha envelope EC/SED is 1.012/0.844 (1033) and 1.099/0.733 (1046). These patterns are not a valid LRTC inference: the time range is too short and filter-induced correlations substantial.

![Band waveform and envelope DFA controls](../figures/pilot_scaling/band_scaling_controls.png)

The legacy one-scale ratio on newly filtered central 12 s delta signals is EO/EC/SED 0.664/0.655/0.679 (1033) and 0.638/0.656/0.676 (1046); it resembles the historical descriptive trend without being a reproduction. The actual source code differs from the manuscript's Higuchi method, and the 44 historical table discrepancies are independently catalogued below. No group inference, diagnostic claim or mechanism of consciousness is supported.

## Historical table reconciliation

A restricted numeric parser extracts the ten captioned Hurst tables from private main.tex, mapping the 600 cells by subject/condition/channel/band. Compare to the existing normalized band_hurst.csv (workbook source and row retained). With absolute tolerance 0.0001 (greater than the expected four-decimal rounding error), 556 match within tolerance and 44 do not. Largest absolute difference 0.065083, 1057 EC C3 beta. See [discrepancy ledger](../results/historical/reconciliation/discrepancies.csv) and [counts](../results/historical/reconciliation/summary.json). A conspicuous concentration is 20 discrepancies in 1057. The workbook values are canonical **only for the historical spreadsheet export**, not declared scientifically true; do not silently amend the archived manuscript or infer which mismatched source was correct. Preserve both; raw reproduction is still necessary. Original files remain private and untouched.

## Reproduce

After the prerequisite outputs in [ICA/ordinal pilot](ICA_AND_ORDINAL_PILOT.md):

```bash
python -m pip install -e '.[eeg,qc,ica]'
python scripts/scaling_pilot.py --pre-root results/new/pre-ica-v1 --ols-root results/new/revised-ols-v1 --ica-root results/new/ica-pilot-v1 --subjects 1010 1033 1046 --out results/new/scaling-pilot-v1
# Only if the private manuscript is available:
python scripts/reconcile_hurst_tables.py --manuscript archive/original_2025/main.tex --workbook-csv results/historical/band_hurst.csv --out results/new/historical-hurst-reconciliation-v1
python -m unittest discover -s tests -v
```

Actual pilot: 105 observed traces, 20,055 feature fits, 66,150 profile rows and 37,440 surrogate feature fits (30 OLS traces, 48 surrogate realizations each), 5904 synthetic diagnostic rows. The manifest defines all scale grids. Committed [observed summaries](../results/pilot_scaling/observed_summary.csv) select full20/core12, fit_range upper_500ms_2s/kmax_16/one_scale, and [surrogate](../results/pilot_scaling/surrogate_summary.csv) and [synthetic summaries](../results/pilot_scaling/synthetic_summary.csv) are aggregated tables (eight significant digits). The three figures are aggregate; per-channel curves, individual fit rows, surrogate draws, and all signal waveforms remain under ignored results/new. The historical discrepancy ledger contains only keyed numeric table entries and provenance, no ancillary content.

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, matplotlib 3.10.8. 47 tests passed; private-workbook test skipped. Numerical tests validate scale fit, block guard, affine invariance, Higuchi normalization, phase-surrogate spectrum, synthetic covariance/DFA and envelope behavior; parser tests verify keyed matching and duplicate/missing detection. The full dependency lock is pending.

## Release gate

Do not report H or LRTC as a cohort finding from 20 s. Complete independent quality/reference/ocular validation across participants, obtain longer comparable segments with appropriate missingness rules, calibrate the envelope fitting range on the actual preprocessing and sufficient durations, and establish a primary metric before cohort inference. A 60 s objective is itself subject to artifact and estimator-specific suitability. If long-duration data cannot meet those criteria, use explicitly finite-scale features, refrain from long-memory claims and state the limitation. Keep robust participant-level paired comparisons and multiplicity control for the final analysis.
