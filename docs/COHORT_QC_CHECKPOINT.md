# Cohort QC checkpoint — 22 December 2026

**Method feasibility only; no new scientific features, cohort effects or publication claim.** This short record supports later documentation by the project author. The original three participants are the reviewed development pilot. The seven remaining participants constitute an automatic extension with manual artifact/component review pending. No entropy, spectral or scaling result was consulted or computed in the extension.

## Acquisition and fixed screening

All 30 original BrainVision recordings (90 triplet files; 8,512,878,458 bytes) are now present and independently SHA-256 verified against the pinned ds005620 manifest. The [verification ledger](../results/cohort_qc/verification.csv) contains file-level hashes and status; raw data remain local and ignored. Each 5-minute awake recording contributes its centered 60 s; sed2 contributes its 60 s recording. Reuse full-recording 0.1–30 Hz FIR, 250 Hz resampling, original five targets, same technical reference rule and residual masks as in the [pilot](ARTIFACT_REVIEW.md). The QC-only runner caches the initial filter/reference and pre-ICA data in one read, omitting all outcome computations. Compare the old full-condition OLS guard, balanced revised OLS and fixed 20-component Picard ICA; record blocked models explicitly. The prior pilot's post-hoc Iz exception applies only to 1046. The other seven receive no newly reviewed artifact or channel exceptions.

| Automatic extension | EO | EC | SED |
|---|---:|---:|---:|
| Available 5 s epochs | 84 | 84 | 84 |
| Initial all-active-scalp 150 µV screen pass | 83 | 84 | 27 |
| Initial residual ocular advisories | 10 | 30 | 18 |
| Native-rate raw jump advisories | 0 | 22 | 24 |
| 70–100 Hz advisories | 0 | 1 | 4 |

The original guard remains a screen, not artifact certification. Large-amplitude SED is preferentially screened out; do not equate the amplitude criterion with physiological or non-neural truth. EMG is absent in 16/30 recordings (15 from the new extension and 1 pilot), so lack of EMG confirmation cannot clear muscle events. Raw signals/epoch visualizations, full masks and ICA fits remain local.

## Technical and correction observations

- Four new participants have provisional low-variance reference exclusions: 1055 T7/TP9/TP10; 1064 TP10; 1067 C1/CP2/FC2/TP8/TP10; 1071 CP1/P5/P7/Pz/TP9. No target flagged. The [native-rate corroboration ledger](../results/cohort_qc/technical_flags.csv) keeps filtered criteria separate from raw plateaus: 6/17 new filtered channel-condition flags have all 12 raw epochs technically flagged (zero native peak-to-peak); the other eleven do not meet that raw rule. These low-variance exclusions are provisional, not automatically proven acquisition failures.
- 1055 SED P8 has recurrent large localized excursions in the fixed-scale visual spot-check (all 12 epochs >150 µV; max active scalp excursion 2590.9 µV). 1062 has raw jump holds in 10 EC and 8 SED epochs; 1064 has jump holds in all 12 EC and all 12 SED epochs (not EOG technical failure). Hence one 1062 training fold lacks enough eligible EC epochs; 1064 cannot fit a balanced candidate. 1071 SED has zero initial all-scalp amplitude passes. The causes of the advisories remain to be reviewed; these are not permanently excluded people.
- Revised OLS full fits completed in six of seven; five have both balanced folds and test data in every condition. 1062 supplies two independent held-out diagnostics from a single feasible fold. ICA fitting completed for five, four pass all convergence/component-count guards; 1067 has a blocked component-selection fold. Models not run are distinct from interval unavailable. Among the 27 new condition/fold rows in jointly valid ICA-OLS comparisons, OLS has lower median absolute target–EOG correlation in 17. This does not establish neural-signal preservation or independence between folds. See [held-out summary](../results/cohort_qc/heldout_summary.csv).
- Apply the previously developed 1046 localized-amplitude rule to the new subjects **as sensitivity only**: P8 (1055); C5/CP4/CPz/P8/POz/TP9 (1062); O2/PO3 (1064); T7/TP7 (1071). It improves some amplitude-only screens (e.g. 1055 SED 0→3 of 12; 1071 0→9), but no new guarded common-start 30 s interval under the *initial* reference/EOG method with retained advisories. This linear re-reference sensitivity retains old advisory flags; it is neither a refitted ocular model nor a new approved exclusion. No changes to the primary masks. See [spatial sensitivity](../results/cohort_qc/spatial_sensitivity.csv).

## Availability and next methodological decision

| Group | OLS common-start 30 s | OLS common-start 20 s | ICA common-start 20 s |
|---|---:|---:|---:|
| Previously reviewed pilot (3) | 0 | 2 | 1 |
| Automatic extension (7) | 0 (1 model blocked) | 0 (1 model blocked) | 0 (2 models not run) |

A stricter diagnostic holding initial amplitude/HF/jump advisories and neighboring epochs, without refitting, leaves only 1033's primary OLS 20 s common-start excerpt. This is a post-hoc sensitivity (not a different final protocol).

**Equal-duration, different-start feasibility only:** the three conditions are separate recordings; matching the same relative second is an earlier design choice rather than verified physiological alignment. Keep every existing guard, duration, centrality criterion and tie break exactly; allow each condition its own nearest-center contiguous interval. No outcome data or interpolation, and no exported EEG intervals or computed features. The [sensitivity table](../results/cohort_qc/interval_sensitivity.csv) gives per-condition longest guarded runs and feasible starts. OLS 20 s is feasible for 1033, 1046 and 1060 (1060 EO 0–20, EC 30–50, SED 0–20 s). OLS 30 s is feasible only for 1046 (EO 5–35, EC 20–50, SED 15–45 s). ICA remains limited to 1046 for 20 s. No 60 s under either rule. 1060 is automatic-only pending manual review. Different times introduce within-state temporal selection and cannot be mixed unknowingly with the initial pilot. Do not adopt this sensitivity as a final protocol or interpret any LRTC result.

Next: review the repeated localized excursions and native jump patterns with actual raw and neighbor traces, decide reference exclusions based on quality evidence independent of feature outcomes, assess additional awake recording context under a predeclared duration/position rule, and decide whether sufficient matched data exist. Sed2 is only 60 s; longer scaling estimates may be infeasible. Do not loosen screens just to obtain N=10 or infer from channels as independent samples.

**Follow-up (23 December):** see [electrode evidence and full reference refit](ELECTRODE_EVIDENCE_REVIEW.md). No additional matched 20 s subject resulted from this sensitivity; broader awake-recording context remains to be assessed.

## Reproduce

After installing optional dependencies and generating the prior pilot checkpoints:

```bash
python -m pip install -e '.[eeg,qc,ica]'
python scripts/acquire_data.py --all
python scripts/cohort_qc_extension.py --stage verify --out results/new/cohort-qc-extension-v1
python scripts/cohort_qc_extension.py --stage screen --out results/new/cohort-qc-extension-v1
python scripts/cohort_qc_extension.py --stage compare --out results/new/cohort-qc-extension-v1
python scripts/spatial_artifact_review.py --pilot-root results/new/cohort-qc-extension-v1/validation --review-root results/new/cohort-qc-extension-v1/residual --out results/new/cohort-spatial-sensitivity-v1 --no-plot
python scripts/summarize_cohort_qc.py --pilot-root results/new --extension-root results/new/cohort-qc-extension-v1 --verification results/new/cohort-qc-extension-v1/verification.csv --out results/new/cohort-qc-summary-v1
python -m unittest discover -s tests -v
```

Screen/compare may be run as distinct batches with `--subjects`; status files are per subject, and existing outputs are not overwritten. Models/errors are recorded individually; no final results from blocked cases. The summary CSVs in [results/cohort_qc](../results/cohort_qc/) are small aggregate quality/provenance tables, not recordings or individual samples. Python 3.12.16, MNE 1.13.2, NumPy 2.3.5, SciPy 1.17.0; montage name standard_1005 emitted a deprecation warning for MNE 1.14, so exact dependency locking and montage verification remain pending. 51 tests passed; one private-workbook test skipped.
