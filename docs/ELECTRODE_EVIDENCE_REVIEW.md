# Electrode-locality and reference sensitivity — 23 December 2026

**Exploratory QC, not a final artifact classifier or final exclusion protocol.** No outcome features (PSD, entropy, wavelets or scaling) were used or recomputed. All 90 source files (30 BrainVision recordings) were independently reverified against `data/source_manifest.csv` after restoring the source data. The prior pilot and its primary masks remain untouched.

## Native-rate corroboration

For the seven extension subjects, start from the same fixed, original 60 s excerpts and previously excluded technical channels. At each 5 s epoch, compare every active scalp electrode with its four nearest active neighbors, determined from the approximate MNE standard_1005 montage (not measured electrode positions).

- Local amplitude advisory: peak-to-peak greater than 150 µV and twice the neighbors' median; median absolute correlation below 0.4. Require corroboration in the **same** epoch on the filtered CAR signal before and after initial full-excerpt OLS, and the native-rate CAR signal.
- Native adjacent-sample step advisory: greater than 100 µV, more than four times the median nearest-channel maximum step in a ±2 ms neighborhood and no other eligible scalp or EOG channel above 100 µV in that neighborhood. Low variance/plateau findings remain a separate technical diagnostic. A large difference is not necessarily a discontinuity: a periodic large-amplitude waveform also triggers this test.
- Propose a non-target electrode for exploratory reference exclusion only if either rule is corroborated in at least 3 of 12 epochs of the **same condition**. Apply the candidate reference consistently across all conditions. If a target is recurrently flagged, hold the relevant epochs for review; do not remove the target. Fixed thresholds are engineering heuristics, not thresholds validated to distinguish artifacts from physiological EEG.

Eight electrode/participant pairs meet this rule, with no new target holds.

| Subject | Condition | Candidate | Triple-local epochs | Isolated-step epochs |
|---|---|---|---:|---:|
| 1055 | SED | P8 | 6 | 0 |
| 1062 | EC | C1 | 0 | 10 |
| 1062 | SED | CP4 | 0 | 4 |
| 1062 | SED | P8 | 4 | 3 |
| 1062 | SED | TP9 | 3 | 0 |
| 1064 | EC | F1 | 0 | 12 |
| 1071 | SED | T7 | 3 | 1 |
| 1071 | SED | TP7 | 10 | 0 |

1057, 1060 and 1067 have no new recurring candidates under this rule. This does not certify their traces as clean.

### Visual review limitations

The ten automatically saved representative local/jump plots were inspected in overview (one strongest example per candidate, condition and qualifying evidence type, including a single T7 step advisory). C1 (1062 EC) and CP4 (1062 SED) show large periodic oscillations, rather than an isolated step; F1 (1064 EC) shows repeated sharp periodic excursions. Their high amplitudes relative to most neighbors support targeted investigation for interference but do not establish its source. P8 (1062 SED) includes a large abrupt excursion with a smaller simultaneous change in P6. TP9 (1062 SED) shows slower drift. P8 (1055 SED) is particularly large compared with neighbors; T7 and TP7 (1071 SED) show prominent excursions with some shared neighboring activity. These are reasons to test a reference sensitivity, not diagnoses. Full epoch-by-epoch expert review and line-interference characterization are still pending. Native local display is thinned for plotting, but all numerical calculations use every sample; independent channel y-scales require reading the labeled amplitudes. Raw traces and plots remain local. 

## Full sensitivity refit

For 1055, 1062, 1064 and 1071: rebuild the recorded-average reference preserving the old exclusion set, add only the new non-target candidates, recompute the initial ocular regression and raw/residual QC, then fit revised balanced OLS if feasible. All old human review annotations and thresholds are retained. The held-out folds are disjoint for each fit and use eligible training epochs only; QC and reference-candidate selection saw the whole fixed excerpt, so these are conditional fit diagnostics, not a fully independent validation of the selection pipeline. EOG correlation fell in 17/18 held-out condition/fold rows, but increased in 1062 EC last-to-first; reduction is not evidence that neural signal was preserved. No ICA refit was attempted under the new reference.

| Subject | Baseline longest guarded SED (s) | New longest guarded SED (s) | New longest guarded EC (s) | Outcome |
|---|---:|---:|---:|---|
| 1055 | 0 | 10 | 5 | No matched 20 s windows |
| 1062 | 0 | 0 | 15 | No matched 20 s windows |
| 1064 | Not run | Not run | Not run | SED had 0 eligible base epochs; fit blocked |
| 1071 | 0 | 40 | 10 | No matched 20 s windows |

For 1071, guarded SED epochs increased from 0 to 9 of 12, with 40 s maximum continuity (35 s with added buffer). 1055 SED increased from 0 to 3 guarded epochs. Across the three completed fits, neither common-start nor independent-start 20/30/60 s windows are feasible across all three states. Additional 5 s advisory buffering also recovers no matched intervals. Three subjects without new candidates were not refitted. Nonrun is distinct from a fitted but unavailable interval.

The previous cohort availability thus remains unchanged: two provisional OLS 20 s common-start subjects (1033 and 1046), three if equal-duration independent starts are used (plus 1060); 30 s independent-start is feasible only for 1046. These are feasibility results, not final analysis sample sizes. No thresholds were relaxed, no target was removed, no missing fragments were interpolated or concatenated, and no new reference was adopted in the primary cohort pipeline.

## Next step

Predeclare and evaluate a broader awake-recording search with the same fixed duration, segmentation, quality guards and deterministic selection rule in all conditions, while SED has only 60 s. Treat temporal-position sensitivity explicitly. Validate candidate windows with waveform review and consider a comparable independent validation before any inference. If matched data remain insufficient, report that limitation rather than weakening the gates to reach N=10.

**Follow-up:** [extended awake-context feasibility](AWAKE_CONTEXT_REVIEW.md) preserves the earlier center-grid controls and tests the larger awake search space; no reference candidates were selected by outcome.

## Reproduce

Starting from the verified source data and the baseline screen in [cohort QC checkpoint](COHORT_QC_CHECKPOINT.md):

```bash
python scripts/review_electrode_evidence.py --data-root data/raw --pilot-root results/new/cohort-qc-extension-v1 --subjects 1055 1057 1060 1062 1064 1067 1071 --out results/new/electrode-evidence-v1
python scripts/electrode_reference_sensitivity.py --data-root data/raw --base-root results/new/cohort-qc-extension-v1 --evidence-root results/new/electrode-evidence-v1 --annotations docs/ARTIFACT_REVIEW_ANNOTATIONS.csv --subjects 1055 1057 1060 1062 1064 1067 1071 --out results/new/electrode-reference-sensitivity-v1
python scripts/summarize_electrode_review.py --evidence-root results/new/electrode-evidence-v1 --refit-root results/new/electrode-reference-sensitivity-v1 --baseline-summary results/cohort_qc --out results/new/electrode-review-summary-v1
python -m unittest discover -s tests -v
```

Output paths must be fresh; locally generated data/plots are ignored by Git. [Aggregate QC CSVs](../results/electrode_review/) contain no waveforms. Python 3.12.16, MNE 1.13.2; full dependency locking and external expert validation remain pending. Tests: 57 run, 56 passed, one skipped (private workbook fixture).
