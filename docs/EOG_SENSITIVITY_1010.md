# Ocular regression sensitivity: subject 1010 (22 December 2026)

**Exploratory sensitivity analysis, not a validated artifact-correction protocol.**

## Why test this?

The historical workflow appears to have used the initial filter only; this is Laura's recollection, not a claim about every archived script. The first pilot found strong correlations between scalp EEG and the auxiliary channel labeled VEOG in wakefulness.

The data producers describe EOG-based linear regression as part of their spontaneous EEG preprocessing, followed by 5 s epochs and AutoReject. Their paper uses a different resampling rate, passband, reference and artifact procedure from this project's historical baseline. Their publicly linked code explicitly assigns VEOG/HEOG to EOG and EMG to muscle recording. This supports using the first two as ocular regressors, but does not establish that regression can perfectly distinguish ocular and neural signals.

References: Bajwa et al. (2025), *Scientific Reports* 15, 32746, [DOI: 10.1038/s41598-025-12695-z](https://doi.org/10.1038/s41598-025-12695-z), Methods/Preprocessing; [authors' code](https://github.com/SugarLab/Anesthesia_PCI_Cont/blob/main/Anesthesia%20script%20scores/rest_processing_I_V3.py); Gratton et al. (1983), [DOI: 10.1016/0013-4694(83)90135-9](https://doi.org/10.1016/0013-4694(83)90135-9). We implemented our own linear least-squares sensitivity analysis, not the authors' complete pipeline.

## Controlled pilot design

- Same verified files, channels, 0.1–30 Hz FIR, 250 Hz resampling and 60 s segments as the preceding pilot.
- Compare filter-only with centered ordinary least-squares subtraction using simultaneously recorded VEOG and HEOG; fit separately for each condition over the 60 s segment. Preserve EEG means. No re-referencing, explicit epoch rejection, ICA, interpolation or EMG regression.
- Re-evaluate regression on two non-overlapping 30 s blocks: learn coefficients from the first half and assess the second, then swap. Do not stitch cross-fit signals for nonlinear scaling. Correlation on the fitted data is nearly zero by construction and not proof of artifact removal.
- For direct comparison, amplitude-histogram entropy uses 100 bins (101 edges), as in the baseline, shared across all six condition × processing signals per channel. Also export within-variant pooled entropy to show range dependence. Both are amplitude-histogram entropy, not entropy rate.
- Compute the same remaining PSD, R/S and DFA features as baseline; 150 rows (75 per variant). Baseline reproduces the previous exploratory run numerically.

## Results (one subject, descriptive averages across five EEG channels)

| Condition | Filter only (entropy bits) | EOG regression (entropy bits, jointly pooled edges) | EOG regression (variant-specific pooled edges) |
|---|---:|---:|---:|
| EO | 3.925 | 2.896 | 4.608 |
| EC | 5.354 | 3.123 | 4.841 |
| SED | 4.215 | 4.094 | 5.820 |

The previous filter-only order EO < SED < EC becomes EO < EC < SED in the regression sensitivity run. Both post-regression histogram-edge choices give the new order, but the numerical values depend on the range. This is a finding about method sensitivity in one subject, not a conclusion about consciousness or the ten-subject cohort.

| Condition | RMS before (µV) | RMS after (µV) | Max absolute peak before (µV) | Max absolute peak after (µV) |
|---|---:|---:|---:|---:|
| EO | 54.79 | 11.09 | 344.34 | 71.90 |
| EC | 65.57 | 12.69 | 202.08 | 57.74 |
| SED | 28.84 | 25.98 | 165.56 | 124.14 |

RMS is over the five-channel segment. The large reduction in awake amplitude warrants caution: regression may subtract shared neural variance as well as ocular contamination. No claim is made that the residual signals are clean.

Held-out 30 s diagnostic: metric is the average over the two EOG channels of median absolute EEG–EOG Pearson r across five scalp channels. Ranges are the two swapped train/test folds (not confidence intervals).

| Condition | Before, held out | After, held out |
|---|---:|---:|
| EO | 0.813–0.912 | 0.198–0.576 |
| EC | 0.591–0.655 | 0.380–0.414 |
| SED | 0.201–0.338 | 0.115–0.122 |

## Reproduce locally

```bash
python scripts/acquire_data.py --subjects 1010 --verify-only
python scripts/eog_sensitivity.py --data-root data/raw --subject 1010 --out results/new/pilot-1010-eog
```

This writes metrics, coefficients and diagnostics, run parameters and a before/after waveform and PSD figure. Outputs remain local and are not final results. 17 automated tests passed; the private workbook re-extraction test was skipped. The historical tables and default analysis were not modified.

## Next scientific gate

Check full-scalp reference and ocular topography; compare a defensible reference convention and cleaned epoch strategy without selecting for a desired entropy ordering. Consider the effect of epoch rejection on long-scale estimators; do not concatenate discontinuous EEG epochs and call them continuous. Report sensitivity of histogram bins and scaling windows, and retain all methodological variants. Only after agreement on this analysis plan should we process all subjects and run paired inference. 
