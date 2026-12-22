# Residual artifact rejection and review — three-participant pilot

**Exploratory QC and selection, 22 December 2026. Not a validated clean-data label or final cohort protocol.** Uses previously checksum-verified subject 1010, 1033 and 1046 raw recordings and average-reference + ocular-regression candidates. The original project results and the earlier baseline are unchanged. No entropy, scaling, PSD features, or condition effects were used to select windows. All machine-generated plots, samples and comparisons remain local.

## 1. Evidence and fixed screens

The nine BrainVision marker files each list just an initial stimulus marker, not artifact intervals. There are no independent ground-truth quality labels. Visual review in this work is targeted, not blinded expert annotation.

- Apply the earlier subject-level exclusions from all three average-reference sets (1010 CP1 and 1046 FCz; neither is a target). Do not treat initially recorded auxiliary channels as scalp.
- Review all 108 disjoint five-second epochs of the same fixed 60-second segments (awake start at 120 s, sed2 at 0 s).
- Raw technical screen: peak-to-peak < 1 µV or a run of exactly equal raw samples lasting at least 0.2 s in an active scalp or EOG channel. Pad a detected active scalp technical failure by one epoch on each side; if either EOG regressor fails, block the entire previously fitted condition pending refitting. Adjacent raw sample steps > 100 µV are advisory. These are operational pilot values, not established device limits. Raw plateau detection is within each five-second epoch; a plateau split at a boundary can be missed.
- Compare the existing fixed residual amplitude screen (100/150/200 µV peak-to-peak); evaluate targets separately from all reference-contributing scalp channels. The 150 µV scalp rule is the working conservative candidate, not a validated artifact classifier. High amplitude can be neural.
- Residual ocular advisory: filtered EOG peak-to-peak >100 µV and maximum absolute concurrent residual EEG–EOG correlation >0.5 in the five targets for the same EOG channel. This is imperfect because correlations within short windows can reflect genuine shared activity.
- High-frequency advisory: Welch spectra of raw scalp after re-reference (before 30 Hz analysis low-pass); RMS 70–100 Hz and ratio of 70–100 to 1–30 Hz power each exceed robust log-z 5 within that channel/recording. A high-frequency burst may be muscle or other noise/activity. Inspect the band-passed raw EEG and EMG auxiliary when available. Lack of an HF flag does not establish absence of muscle artifact.
- A probable non-neural event seen during targeted review can be marked reject; ambiguous cases remain hold. [Authored review annotations](ARTIFACT_REVIEW_ANNOTATIONS.csv) only add a reject or hold and never override an automated exclusion or label an epoch definitively clean. These are exploratory judgments by a single non-blinded review, not external truth.

The method is inspired by separating physiological/electronic artifacts and visual plus automatic checks, as described in [FieldTrip's artifact overview](https://www.fieldtriptoolbox.org/tutorial/preproc/artifacts/), [manual/visual tutorial](https://www.fieldtriptoolbox.org/tutorial/preproc/visual_artifact_rejection/), and [automatic artifact rejection tutorial](https://www.fieldtriptoolbox.org/tutorial/preproc/automatic_artifact_rejection/). The numeric thresholds here are our own exploratory rules. MNE/AutoReject source and limitations are discussed in the [preceding reference review](REFERENCE_REVIEW_1010.md).

## 2. Results

No additional exact plateau or near-flat raw epoch was detected in the reference-contributing electrodes or EOG after the earlier CP1 and FCz exclusions. No EOG fit was blocked. This does not rule out transients missed by the technical screen. Seven epochs exceed scalp 150 µV despite all five target electrodes being below that threshold; rejecting at the scalp level is conservative because the average reference mixes channels.

| Participant | Condition | Epoch relative to pilot minute (s) | Channel | Peak-to-peak (µV) | Description |
|---|---|---:|---|---:|---|
| 1033 | SED | 30–35 | P1 | 165.6 | isolated abrupt step, probable artifact |
| 1033 | SED | 55–60 | F5 | 196.3 | isolated step-like deflection, probable artifact |
| 1046 | SED | 0–5 | Iz | 231.9 | localized large excursion |
| 1046 | SED | 5–10 | Iz | 164.5 | localized large excursion |
| 1046 | SED | 10–15 | Iz | 159.8 | localized large excursion |
| 1046 | SED | 20–25 | Iz | 190.9 | partly shared large excursion |
| 1046 | SED | 30–35 | Iz | 168.9 | partly shared large excursion |

Additional targeted raw review:
- 1010 EO 40–45 s: T8 and FT8 exhibit simultaneous raw adjacent-sample steps of +133.5 and +136.5 µV at 44.7466 s. Visual native-rate traces show sharp transient and surrounding oscillations. Treat as probable artifact; electrical vs physiological source unknown.
- 1033 EC 30–35 s: brief 70–100 Hz burst in 17 scalp channels, strongest in temporal/frontal locations, coincides with a burst in the recorded EMG around 32–33 s. Likely muscle artifact. Treat as probable artifact, not proof of its cause.
- 1046 EO 35–40 s: FC6/FC4 high-frequency burst around 37–38 s; EMG is active in the window but no equally clear isolated simultaneous burst. Hold for review.
- 14 ocular advisories (1010 EC seven, 1033 EO one/EC three, 1046 EC three). In 1010 EC the residual target traces are small while the EOG has large movements; no complete manual classification of all ocular cases. Short-window correlation is a reason to hold, not confirmation of contamination.

Automatic screens before reviewed annotations mark 7 exclusions, 16 review holds and 85 passes. After adding the two extra probable-artifact exclusions (the reviewed P1/F5 already failed amplitude), the decision table is:

| Participant | Condition | Excluded by screen or probable artifact | Held for review | Pass (not certified clean) |
|---|---|---:|---:|---:|
| 1010 | EO | 1 | 0 | 11 |
| 1010 | EC | 0 | 7 | 5 |
| 1010 | SED | 0 | 0 | 12 |
| 1033 | EO | 0 | 1 | 11 |
| 1033 | EC | 1 | 2 | 9 |
| 1033 | SED | 2 | 0 | 10 |
| 1046 | EO | 0 | 1 | 11 |
| 1046 | EC | 0 | 3 | 9 |
| 1046 | SED | 5 | 0 | 7 |
| **Total** | | **9** | **14** | **85** |

The screened-out seven amplitude epochs plus two reviewed events are not nine proven physical artifacts; distinguish amplitude screen exclusion from probable artifact review. A passing five-second window is not a clean-data certification; screening can miss artifacts and is not a manual review of every signal.

## 3. Matched continuous-window policy

Use one **30 s uninterrupted interval with the same relative start in all three conditions** per participant. Find common passing epoch positions; choose the interval closest to center (earlier in a tie). No outcome-dependent search, shortening on a per-participant basis, concatenation, or silent imputation. Also report 60-second feasibility and threshold sensitivity. The 30 s choice preserves the previous duration comparison and support for the proposed scaling range, not a validated minimum.

| Participant | Whole-scalp 150 µV + reviewed probable exclusions | With all remaining advisories held out |
|---|---|---|
| 1010 | 10–40 s | unavailable |
| 1033 | 0–30 s | unavailable |
| 1046 | unavailable | unavailable |

Times are relative to the prior 60 s segment. The two screen-only excerpts were generated locally via the explicit exploratory export option. No guarded excerpt was generated. The script writes per-condition absolute starts, rejection reasons, candidate availability and candidate arrays, not final scientific features. Do not silently drop subjects from cohort inference. A long FIR response can spread a transient across epoch boundaries; the one-epoch padding for technical flags is a heuristic, and probable-event padding/filter sensitivity remains to be assessed. A high-amplitude epoch neighboring an accepted interval may still affect the filtered signal.

Relative to the earlier pooled AutoReject which rejected all SED epochs in 1010 and 1046, the revised screen is transparent and avoids equating any amplitude difference with proved artifacts, but still has condition-dependent exclusion/hold patterns. It is **not solved** merely because more sedated data survive.

## 4. Spatial investigation of Iz — post-hoc sensitivity only

Compare all seven high-amplitude scalp cases with the four nearest active electrodes (approximate standard 1005 coordinates). Iz has recurrent slow deflections that are not replicated to the same extent at Oz/O1/O2/PO7. In the first three SED epochs, Iz's peak-to-peak is 2.39–3.30 times its neighbor median and median absolute neighboring correlation is 0.30–0.38. P1 and F5 in 1033 show localized, sharper shifts not mirrored by their neighbors.

A **post-hoc** exploratory spatial rule (>150 µV, >2× neighbor median peak-to-peak, median absolute neighbor correlation <0.4 in at least three epochs of one condition) flagged only Iz in 1046 when applied to all active scalp channels of all nine recordings. This rule was informed by observed pilot flags, not independently validated. Excluding Iz from the reference across all three conditions (in addition to FCz) and re-referencing existing residuals by linearity gives 12/12 scalp-150 passes per condition for 1046; candidate target changes have RMS 0.106/0.113/0.673 µV in EO/EC/SED. The same matched 15–45 s interval becomes feasible **under amplitude-only sensitivity**, but no guarded 30 s interval becomes feasible. Original HF/ocular/jump advisories are retained in that sensitivity (not recalculated), and its amplitude-only matched screen does not incorporate manual annotations. Do not choose this reference solely to retain sedated data, claim Iz is certainly non-neural, or bake this observed-data rule into a full-cohort exclusion. It needs independent expert confirmation. Preserve the primary reference and guarded reporting.

## 5. Reproduce

After running the [three-participant validation pilot](VALIDATION_PILOT.md), use fresh output directories:

```bash
python scripts/residual_artifact_review.py --data-root data/raw --pilot-root results/new/validation-pilot-v1 --subjects 1010 1033 1046 --out results/new/residual-review-v1
python scripts/spatial_artifact_review.py --pilot-root results/new/validation-pilot-v1 --review-root results/new/residual-review-v1 --out results/new/spatial-review-v1
python scripts/raw_advisory_review.py --data-root data/raw --pilot-root results/new/validation-pilot-v1 --review-root results/new/residual-review-v1 --out results/new/raw-advisory-review-v1
python scripts/select_artifact_windows.py --pilot-root results/new/validation-pilot-v1 --review-root results/new/residual-review-v1 --annotations docs/ARTIFACT_REVIEW_ANNOTATIONS.csv --out results/new/artifact-window-selection-reviewed-v1
python -m unittest discover -s tests -v
```

The selector defaults to no export of screen-only candidates; add `--export-screen-only` on a fresh path for explicitly exploratory excerpts. This run tested that flag; it produced two candidate caches (1010 and 1033), never a final artifact-free dataset. Tests: 28 passed, one skipped (private source workbook absent). Source software versions as in the prior validation. The reviewed annotation CSV is authored aggregate QC decision metadata, no waveform samples. Raw signals and generated images/caches are ignored.

## 6. Decision

Keep the reviewed rejection/hold module as a reproducible pilot tool. **Do not adopt the guarded result as proof that no suitable EEG exists, nor relax it solely to recover a sample size.** Next independent method comparison: evaluate event-specific ocular residuals and a balanced ICA alternative (if sufficient rank/samples and defensible component decisions), with held-out validation, manual review and explicit uncertainty on unknown reference and filter ringing. Review ambiguous windows before deciding a matched duration and reference protocol; consider a small independent set of participants without looking at entropy. Run cohort features only once admissibility, missingness and analysis rules are fixed.
