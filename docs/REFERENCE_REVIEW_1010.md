# Reference and residual artifact review — subject 1010 (22 December 2026)

**Pilot sensitivity only. No changes to the historical results or default pipeline.**

## Data and design

The three verified ds005620 v1.0.0 BrainVision recordings have 65 recorded channels; their BIDS EEG/channel metadata give EEGReference and EEGGround as n/a and label VEOG, HEOG and EMG as EEG. The BrainVision channel reference fields are blank. The source paper describes a frontal reference, but the named acquisition electrode is not recoverable from these files; its accompanying code creates a zero-valued reference channel without identifying its physical position. Treat the original recorded reference as unknown, not as a confirmed average or a known frontal electrode. Reclassify VEOG/HEOG as EOG and EMG as EMG; use only 62 scalp channels in the average. No EMG regression.

Same FIR 0.1–30 Hz, 250 Hz resampling, and centered continuous 60 s windows (EO/EC start 120 s, SED start 0 s) as the previous pilot. Five target EEG channels C3, C4, P3, P4 and Fz. Compare filter only, linear EOG regression only, recorded-scalp average, average plus EOG regression, and average with an unnamed implicit zero reference plus EOG regression. No reference chosen to maximize/preserve an entropy difference. The EEG–EOG correction is fitted per condition; inspect out-of-block behavior before interpreting any residual signal. Histogram entropy uses 100 common bins per target channel across all 15 signals for absolute comparisons and separate common edges within each variant as a sensitivity check. These features quantify amplitude distributions, not entropy rate.

## Channel review

No channels under the exploratory flat cutoff of 1 µV peak-to-peak in the filtered segment. The robust absolute log-RMS z > 5 screen flagged AF3, AF4, AFz, Fp1, Fp2, Fpz (awake recordings) and CP1 (SED); this is advisory, not an automatic declaration of bad channels. Frontal low amplitudes may reflect the acquisition reference; avoid indiscriminate exclusion.

CP1 is especially concerning: unfiltered SED standard deviation 0.431 µV, peak-to-peak 5.0 µV, filtered standard deviation 0.274 µV (nearby channels 26–35 µV filtered). CP1 has 56.4/67.5 µV filtered SD in EO/EC. This supports a suspected recording/channel problem; the actual cause is unconfirmed. Use the same candidate reference channel set across conditions. Excluding CP1 in all conditions changes the joint-pooled entropy means from 1.977/1.763/3.160 to 1.980/1.770/3.150 bits (EO/EC/SED), respectively. Excluding all seven flagged channels gives 1.948/1.741/3.104 bits. Neither sensitivity changes the ordering. CP1 is not one of the five analysis channels. Do not generalize this specific exclusion to other subjects.

Visual inspection of an identical ten-second excerpt in each condition shows steep synchronous deflections and shared slow fluctuation in awake filter-only traces; the recorded average reduces these, and EOG regression reduces them further. This is a limited excerpt, not a complete manual annotation of all raw EEG. Inspection and the very high common-mode correlations motivate reference sensitivity but cannot distinguish all neural and non-neural content.

## Reference and entropy results (descriptive, one participant)

Median Pearson r across the ten target-channel pairs:

| Variant | EO | EC | SED |
|---|---:|---:|---:|
| Filter only | 0.988 | 0.994 | 0.742 |
| EOG regression | 0.762 | 0.891 | 0.764 |
| Recorded average | 0.232 | 0.291 | 0.077 |
| Recorded average + EOG | 0.095 | 0.168 | 0.039 |
| Implicit zero average + EOG | 0.107 | 0.195 | 0.060 |

A common average changes the spatial covariance by construction; low correlations are not proof that it is a better biological signal. The near-zero fitted EOG correlation is also a mathematical property of least squares. Held-out two-block (30 s each; swap which block trains) average median absolute EEG–EOG r for the recorded average versus average + EOG was 0.590–0.673 → 0.040–0.379 (EO), 0.558–0.588 → 0.158–0.172 (EC), and 0.372–0.383 → 0.158–0.162 (SED). This is evidence of imperfect transfer; no stitched cross-fit feature analysis.

Mean amplitude-histogram entropy in bits (same joint-pooled edges across all variants):

| Variant | EO | EC | SED |
|---|---:|---:|---:|
| Filter only | 3.925 | 5.354 | 4.215 |
| EOG regression | 2.896 | 3.123 | 4.094 |
| Recorded average | 2.297 | 2.572 | 3.396 |
| Recorded average + EOG | 1.977 | 1.763 | 3.160 |
| Implicit zero average + EOG | 1.987 | 1.778 | 3.171 |

The ordering is EO < SED < EC with the filter only; EO < EC < SED with EOG regression only or average only; EC < EO < SED with average plus regression, including the implicit-zero and flagged-channel exclusions. Variant-specific pooled edges give the same ordering as joint-pooled for the two combined variants, but different magnitudes. These values depend on signal amplitude, histogram range and reference; they cannot establish a clinical/physiological effect. Broadband R/S slopes for filter only are 0.746/1.001/0.876; average + EOG gives 0.972/0.962/0.891. Delta R/S means are 0.590/0.623/0.573 versus 0.555/0.543/0.587, likewise demonstrating estimator sensitivity. Slopes beyond expected model ranges and fit quality require review before interpreting as Hurst exponents.

## Residual artifact screen

Split each contiguous minute into twelve disjoint 5 s windows. At an illustrative peak-to-peak cutoff of 150 µV, number of windows in which **all five target** channels are below threshold:

| Variant | EO | EC | SED |
|---|---:|---:|---:|
| Filter only | 1/12 | 3/12 | 4/12 |
| EOG regression | 12/12 | 12/12 | 7/12 |
| Recorded average | 12/12 | 12/12 | 12/12 |
| Recorded average + EOG | 12/12 | 12/12 | 12/12 |

With the recorded average alone, only 1/12, 5/12, 12/12 windows pass across all 62 channels; with average plus EOG, all 36 pass this particular amplitude screen. 100, 150 and 200 µV are exploratory thresholds, not certified quality criteria.

AutoReject comparison: per-channel learned threshold on the average+EOG variant (all 62 scalp electrodes, standard 1005 approximate positions; no private digitization), 36 equal-length epochs with three balanced contiguous folds, seed 42, interpolation grid [1,4], consensus [0.1,0.2,0.3]. Fit and report in-sample log only; no interpolation used in feature calculation. Learned consensus 0.3 and 4 interpolation channels, thresholds 16.9–96.1 µV. Results:

| Condition | Completely rejected | Accepted with all five target channels unflagged | Longest continuous unflagged target run |
|---|---:|---:|---:|
| EO | 0/12 | 0/12 | 0 s |
| EC | 0/12 | 2/12 | 5 s |
| SED | 12/12 | 0/12 | 0 s |

This selected pooled procedure is unsuitable for balanced continuous complexity measurements in this subject. Rejection may reflect the genuine amplitude/state-difference as well as artifacts. Do not optimize thresholds for a desired entropy result, silently discard sedated windows, interpolate analysis channels without quantifying effects, or concatenate disjoint epochs for scaling estimates. AutoReject is not declared unsuitable in all EEG applications or for the source authors' different pipeline.

## Reproduce

Environment tested: Python 3.12.16; MNE 1.13.2, AutoReject 0.4.4, sklearn 1.8.0, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, PyWavelets 1.8.0. (A dependency lock still needs to be produced.)

```bash
python -m pip install -e '.[eeg,qc]'
python scripts/acquire_data.py --subjects 1010 --verify-only
python scripts/reference_review.py --data-root data/raw --subject 1010 --out results/new/pilot-1010-ref
python scripts/reference_exclusions.py --data-root data/raw --cache results/new/pilot-1010-ref/full_scalp_segments.npz --out results/new/pilot-1010-ref/exclusions
python scripts/autoreject_review.py --cache results/new/pilot-1010-ref/full_scalp_segments.npz --out results/new/pilot-1010-ref/autoreject
python -m unittest discover -s tests -v
```

Output directories must be new. Reference review writes 375 feature rows, channel QC, reference diagnostics, threshold grid, trace plot and local cached EEG segments; exclusion check writes raw flagged-channel statistics, held-out diagnostic and entropy sensitivity; AutoReject writes epoch decisions and learned thresholds. Local raw data, derived waveforms and exploratory machine outputs are ignored, not committed. 20 tests passed; one private workbook re-extraction test skipped. Feature output is not a final cohort dataset.

## Decision to discuss

Candidate: clearly defined recorded-scalp average with suspect channels evaluated using independent QC (CP1 merits review/exclusion from reference across the pilot conditions), then EOG regression if supported by held-out residual diagnostics. Keep filter-only as an explicitly historical baseline, not the primary cleaned workflow. Before full cohort inference, validate with additional participants and manual/channel-level QC; predefine rejection/exclusion and equal continuous-window duration, PSD/entropy/scaling sensitivity, and keep condition-level availability reports. Do not claim coherence loss or consciousness differences from this pilot. Review bandwidth, window placement (SED is 60 s vs EO/EC five minutes), and the very strong effect of amplitude on entropy.

## Sources

- Dataset: [OpenNeuro ds005620 v1.0.0](https://doi.org/10.18112/openneuro.ds005620.v1.0.0), [versioned BIDS metadata](https://github.com/OpenNeuroDatasets/ds005620/tree/1.0.0/sub-1010/eeg).
- Bajwa et al. (2025), [Scientific Reports](https://doi.org/10.1038/s41598-025-12695-z), methods and [authors' analysis code](https://github.com/SugarLab/Anesthesia_PCI_Cont/blob/main/Anesthesia%20script%20scores/rest_processing_I_V3.py).
- [MNE: setting the EEG reference](https://mne.tools/stable/auto_tutorials/preprocessing/55_setting_eeg_reference.html).
- Jas et al. (2017), [Autoreject: Automated artifact rejection for MEG and EEG data](https://doi.org/10.1016/j.neuroimage.2017.06.030).
