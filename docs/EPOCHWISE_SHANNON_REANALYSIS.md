# Epoch-wise Shannon amplitude entropy — 23 December 2026

## Frozen plan (defined before inspecting new entropy outcomes)

This recalculates the original project's **broadband histogram amplitude Shannon entropy** using the same frozen accepted epochs and revised-OLS signal as [epoch-wise PSD](EPOCHWISE_PSD_REANALYSIS.md). It is a new exploratory reanalysis, not an exact reproduction of the old workbook. No feature-based selection or new reference/exclusion is permitted (1071 alternate sensitivity excluded from this cohort).

- Main: 4 × 5 s accepted epochs per condition EO/EC/SED, six subjects (1010, 1033, 1046, 1057, 1060, 1067), five target channels C3, C4, P3, P4, Fz. Strict buffered awake-outside-center selection: five subjects (same without 1057). Six-epoch budget sensitivity and matched-subject expanded subset as in the PSD analysis. All 54 selected source files reverified, regenerate frozen QC and exact starts, verify selection audit against previous PSD run, no fallback if mismatch. Use the full filtered 0.1–30 Hz broadband residual; not the 0.5–30 Hz PSD integration band.
- For every subject/electrode, define one common range spanning the union of the epochs selected by all feasible frozen policies/budgets across conditions. For the primary 100 equal-width bins, identical edges are used for all these comparisons. Repeat 50 and 200 bins as sensitivity, using the same endpoints. Ranges are not shared between subjects/electrodes; paired comparisons are primary. No clipping or silent discarded samples.
- Compute an amplitude histogram separately per epoch; sum the counts for each subject/condition/electrode/policy/budget, normalize by the exact number of accepted samples, then use H = −sum(p log2 p) in bits, with empty bins contributing zero. Summing histogram counts does not construct a time series or join samples; epoch order is immaterial to this marginal amplitude quantity. Main 4 × 1250 = 5000 samples per condition/electrode; six-epoch sensitivity = 7500. Also compute the mean of within-epoch histogram entropies on identical common edges and the nonnegative mixture-minus-mean difference (between-epoch amplitude-distribution heterogeneity).
- Repeat using amplitude-standardized data (subtract the mean and divide by the population SD of all selected samples within each subject/channel/condition/policy/budget). Construct a distinct common range per subject/channel in standardized units across all feasible groups; share those edges and use 50/100/200 bins, with identical samples and no clipping. This assesses whether a pattern remains after removing condition-level mean and variance, not a substitute for temporal entropy or an orthogonal measure of physiology. Histogram entropy depends on binning, scale and residual artifacts; values under different edge systems are not interchangeable.
- For each subject/condition, average the five electrode estimates with equal channel weights; compare paired within-participant differences and report median/IQR across participants. No treating electrodes, epochs or samples as independent subjects; no p-values or population claims. Compare the historical workbook for exactly the matched subjects/channels, without replacing or calling the historical values reproduced. Previous historical bin ranges and temporal selection differ, so this is qualitative ordering/sensitivity comparison.
- Preserve per-electrode results, bin edges/provenance, counts and verified sample audit. No raw waveform export or commits. Short epochs, temporal autocorrelation, nonstationarity, residual slow/ocular/movement artifacts, selection and uneven training overlap limit interpretation. Amplitude-distribution entropy does not measure entropy rate, dependence structure, or consciousness. Neither Hurst nor wavelet entropy is estimated in this step.

## Reproduction checks

All 54 source files (18 recordings) passed SHA-256 verification. Each of the six participants reproduced the published center/expanded QC summaries, exact selection starts and residual scalp-amplitude ledgers. As an additional independent signal-identity check, all 270 reconstructed subject/channel/condition/policy/budget broadband PSD powers (5 s spectral estimator) matched the previously published rounded values within numerical tolerance (relative and absolute 10⁻⁸). No spectral outcome was used to select data. Exactly 1,620 channel-level entropy estimates were generated across the two amplitude modes, three bin counts, two selection policies and feasible four-/six-epoch budgets. Histograms include every selected sample and the pooled entropy cannot exceed log2(number of bins); all mixture concavity and equal-sample checks passed.

## Results (exploratory)

Median across participants of the mean of five channel values, for four 5 s epochs and 100 common bins. Units: bits. Values under the standardized mode are measured using their own standardized common ranges, not the physical-amplitude edges.

| Policy | Mode | EO | EC | SED |
|---|---|---:|---:|---:|
| Expanded (N=6) | Amplitude | 4.531 | 4.484 | 5.945 |
| Expanded (N=6) | Standardized | 5.496 | 5.444 | 5.478 |
| Stricter (N=5) | Amplitude | 4.740 | 4.822 | 5.808 |
| Stricter (N=5) | Standardized | 5.471 | 5.480 | 5.452 |

The appropriate descriptive comparison is the median of paired within-participant differences, rather than subtracting cohort condition medians.

| Mode | Contrast | Expanded median (bits) | Increased | Stricter median (bits) | Increased |
|---|---|---:|---:|---:|---:|
| Amplitude | EC − EO | +0.078 | 4/6 | +0.055 | 3/5 |
| Amplitude | SED − EO | +1.453 | 6/6 | +1.271 | 5/5 |
| Amplitude | SED − EC | +1.468 | 6/6 | +1.217 | 5/5 |
| Standardized | EC − EO | +0.006 | 3/6 | +0.005 | 4/5 |
| Standardized | SED − EO | −0.006 | 2/6 | +0.017 | 3/5 |
| Standardized | SED − EC | −0.013 | 3/6 | −0.013 | 2/5 |

- The physical-amplitude SED–EO increase remains positive for all six and all five strict subjects at 50, 100 and 200 bins, respectively. The median for six-epoch selection is +1.266 bits (expanded N=4) and +1.153 bits (strict N=3) at 100 bins. Mean within-epoch entropy also rises in the main comparison (median +1.470 bits expanded and +1.364 bits strict), so the marginal increase is not solely produced by pooling different epoch distributions.
- In contrast, the SED–EO increase nearly disappears after scaling each selected condition to unit variance. Raw median participant-mean channel SD (µV) is EO 4.459, EC 4.441, SED 13.599 expanded; EO 4.968, EC 4.499, SED 13.039 strict. This is consistent with a broader amplitude distribution driving much of the raw histogram-entropy contrast, not evidence of greater temporal complexity. Standardization is a controlled sensitivity, not a causal decomposition; common-bin discretization, drift, residual ocular/movement artifacts and other distribution changes still matter.
- On the same five strict subjects evaluated using the expanded selection, raw median paired SED–EO change is +1.549 bits and standardized −0.005 bits. This separates the selection sensitivity from a change in sample composition.
- Historical amplitude workbook, restricted to the same six subjects and five target channels: participant EO was lower than both EC and SED in 6/6, with median paired EC–EO +1.188 bits and SED–EO +1.532 bits. The new common-bin calculation retains SED–EO direction for 6/6 but EO is lower than both in only 4/6, with EC–EO +0.078 bits. The historical ordering cannot be presented as exactly reproduced. This is a matched-subject descriptive comparison of estimators with different preprocessing and time selections; do not attribute the discrepancy solely to one processing change.

## Scientific interpretation and limits

These are provisional descriptive estimates. We did not perform new EEG expert artifact adjudication; the prior guards and visual-review limitations remain. Raw and standardized Shannon measure binned marginal amplitude distributions, so shuffling samples would leave the pooled estimate invariant. The result does not establish a change in consciousness or temporal dependence, nor a statistical population effect. Observational findings are not evidence of a causal propofol mechanism. No wavelet or Hurst values were computed here. A later analysis must use an explicitly temporal estimator and validate its finite-window behavior if the question is time-series complexity rather than amplitude variability.

## Reproduce

```bash
python -m pip install -r requirements-reference.txt
python -m pip install --no-deps -e .
python scripts/acquire_data.py --subjects 1010 1033 1046 1057 1060 1067
python scripts/recalculate_epochwise_shannon.py --out results/new/epochwise-shannon-v1
python scripts/summarize_epochwise_shannon.py --root results/new/epochwise-shannon-v1 --out results/new/epochwise-shannon-summary-v1
python -m unittest discover -s tests -v
```

The reanalysis requires the committed awake-context and epochwise PSD checkpoints and fails on any mismatch. Optional subject batches must stay within the frozen cohort; fresh output directories are required. The local ignored results contain per-epoch estimates and the recomputed QC ledger, not a stitched waveform. Git-tracked [results](../results/epochwise_shannon/) include per-channel estimates, histogram edge endpoints and units, selection and PSD-signal checks, participant summaries, paired differences, matched historical comparison, and two figures: [paired Shannon](../results/epochwise_shannon/paired_shannon_entropy.svg) and [bin sensitivity](../results/epochwise_shannon/shannon_bin_sensitivity.svg). Both SVGs were rendered and inspected. 73 automated tests executed, 72 passed and one skipped (private historical-workbook fixture).
