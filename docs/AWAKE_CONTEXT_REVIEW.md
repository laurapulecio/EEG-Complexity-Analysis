# Extended awake-context QC sensitivity — 23 December 2026

## Analysis design fixed before expanded-context results

The earlier 60 s center excerpt is a distinct primary feasibility checkpoint. This exploratory analysis asks whether more time in the awake recordings can supply matched **contiguous** 20, 30 or 60 s windows without relaxing rules. Only awake search space changes. Sedation remains exactly the original 60 s center excerpt. No feature values, condition effects or desirable outcomes enter selection.

1. Verify each source triplet against the pinned SHA-256 manifest. Use the same full-recording 0.1–30 Hz FIR and 250 Hz MNE resampling, original montage/technical exclusions and previously retained manual annotations. The 1046 Iz reference variant is retained as in the earlier OLS feasibility checkpoint, not considered a newly verified bad electrode. No new target-channel removal.
2. Use nonoverlapping 5 s epochs on the exact original center-excerpt sample grid; extend it to full in-bounds awake epochs only. No concatenation, interpolation, padding of missing data or cross-record physiological alignment. The nearest-to-recording-center passing interval of the requested length wins, with earlier start breaking exact ties. The 60 s center is re-evaluated separately against prior longest runs as an implementation parity check.
3. Derive the prior native technical, jump and raw HF/low-frequency-ratio screens from the same central 12 epochs and unchanged numerical thresholds. Freeze the central median/MAD for HF advisories when screening new awake epochs; if central MAD is zero, a new positive excursion on that channel is held. Use native rather than downsampled data for these screens. Keep the prior EOG technical failure rule for the original fit. Hold technical failures and adjacent epochs in the broader context, including outside-center EOG failures. Project previously annotated center epochs onto the expanded grid (including probable-artifact neighbor holds); do not extend an Iz-specific hold if Iz was already removed in the previous method checkpoint.
4. Reconstruct the **same** balanced center-trained, condition-specific OLS model, using exactly the old central training eligibility only; apply its fixed coefficients to the broader awake recording. Do not fit on selected expanded epochs. Screen all active scalp channels for >150 µV filtered post-model excursions and apply the same ocular residual guard (>100 µV EOG and |r| >.5 with any target). Preserve HF/jump and technical/manual guards. Require finite correlations. No relaxed classifier. Broader context additionally holds a 5 s neighbor of technical failures beyond the center boundary.
5. Compare equal-duration independent-start feasibility in the original versus extended search. Report temporal position, duration, maximum accepted runs, and whether each selected awake interval overlaps the actual central training epochs. As an additional stricter diagnostic, hold the initial full-center-regression amplitude/HF/jump/technical advisories and their adjacent epochs (the same extra 5 s advisory-buffer concept used in the earlier checkpoint), and require awake intervals to be fully outside the central training excerpt. Sedation is not independently held out by this diagnostic. No data segment qualifies as expert-certified artifact-free merely by passing these screens.
6. Repeat the full context calculation separately for the four previously tested non-target reference sensitivity candidates, using the fixed listed prior exclusion sets. Do not select exclusions based on recovery, and do not mix methods across subjects into a primary cohort. Reference sensitivity remains exploratory. 
7. A failed center-parity check, source mismatch, missing montage, model failure or insufficient eligible epochs is reported explicitly rather than calling it a failed clean-window search. No feature calculation or inference in this stage.

**Limitations:** model training/selection still use the center excerpt, with no fully independent selection-validation dataset. The different-length recordings create unequal opportunities to find passing data and select different relative times within a state. A 20 s interval is not established as sufficient for robust Hurst or low-frequency inference. The extended windows require independent visual/manual review and a defensible sampling policy before any final analysis.

## Separate epoch-wise spectral feasibility (no features)

Before reviewing all expanded results, also define an independent **spectral-only** feasibility diagnostic. Require exactly four accepted disjoint 5 s epochs per condition (20 s cumulative), or six as a sensitivity (30 s cumulative). The spectra would be estimated **within each epoch** then averaged within participant and condition, never by concatenating fragments. Choose eligible epochs closest to each recording's center, earlier tie, with equal counts. Use the identical expanded guarded mask and the stricter buffered/outside-awake mask, keeping reference variants separate. This does not recover a 20/30 s continuous signal, cannot be used to infer Hurst/LRTC or substitute for the original entropy/wavelet estimators, and the number of epochs alone does not validate statistical precision. No spectral features are calculated here. The diagnostic is reported because spectral estimation can use repeated short stationary excerpts when long contiguous runs are scarce, unlike temporal scaling.

## Results

All 90 source files reverified (30 recordings). Each awake recording is 300.0002 s and each sed2 is 60.0002 s at native resolution; the grid uses 60 full awake epochs and 12 complete sed2 epochs per subject (no extra partial samples). The two reference variants yield 14 subject/reference runs; 12 fitted models match the previous central accepted-epoch counts **and** longest guarded-run durations in all three conditions. The original 1064 model and its extra-reference sensitivity are blocked by center training eligibility (zero eligible SED epochs); they are not counted as fitted failures. The input source waveforms and per-epoch QC remain local.

| Reference / policy | Fitted cases | Matched 20 s | Matched 30 s | Matched 60 s |
|---|---:|---:|---:|---:|
| Previous, center-only independent starts | 9 | 3 | 1 | 0 |
| Previous, extended awake | 9 | 3 | 1 | 0 |
| Previous, extra buffer and outside-center awake | 9 | 1 | 0 | 0 |
| Extra reference, center-only | 3 | 0 | 0 | 0 |
| Extra reference, extended awake | 3 | 1 | 1 | 0 |
| Extra reference, extra buffer and outside-center awake | 3 | 1 | 1 | 0 |

The previous reference yields no new matched participant (20 s: 1033, 1046, 1060; 30 s: 1046). The extended awake context **does** enable a new provisional matched candidate in 1071 under its separately pre-existing extra-reference sensitivity (excluded T7 and TP7 in addition to the earlier technical exclusions). Guarded longest EO/EC/SED intervals are now 185/45/40 s, compared with 60/10/40 s in its center-only refit. Under the extra buffer and outside-center awake rule, longest durations are 120/40/35 s. Its nearest strict 30 s intervals begin at EO 90 s, EC 65 s, SED 5 s (absolute recording time); neither awake interval intersects central training data. The sedation interval remains in the original training excerpt. The 1071 result is **not** an approved subject addition or evidence for adopting the exclusion set; do not pool that row with the previous-reference rows into a primary cohort.

For 1046, 20 s strict intervals exist in all three recordings with awake starts 95 and 180 s, outside central training; SED begins at 40 s and overlaps training. All 20/30 s expanded previous-reference feasible cases select the same starts as their original center-only independent-start condition analysis. The expanded search addresses awake bottlenecks but the limited, artifact-prone sed2 excerpt remains the main obstacle.

### Separate-epoch spectral feasibility

| Reference / policy | Four 5 s epochs per state | Six 5 s epochs per state |
|---|---:|---:|
| Previous / extended | 6 of 10 | 4 of 10 |
| Previous / extra buffer, outside-center awake | 5 of 10 | 3 of 10 |
| Extra-reference sensitivity (four tested) / extended | 1 of 4 | 1 of 4 |
| Extra-reference sensitivity / stricter | 1 of 4 | 1 of 4 |

The six feasible previous-reference 4-epoch participants are 1010, 1033, 1046, 1057, 1060 and 1067. The stricter 4-epoch policy excludes 1057. The extra-reference case is 1071, kept separate. These are candidate counts **only**; no PSD was calculated, no fragments were stitched and no population inference was attempted. An epoch-wise PSD analysis is a defensible next methodological branch for short, repeated stationary excerpts; define estimator parameters, participant-level aggregation, and independent candidate review before computing scientific contrasts. Continuous Hurst/scaling and the original long-window analysis remain limited.

### Targeted visual review of the new 1071 candidate

Reconstructed the strict 30 s candidate from the original files and center training indices; numerical maximum scalp p2p matched the saved QC ledger in all 18 epochs. Inspected the five target traces, the largest-p2p active non-target channel and both EOG channels in the 18 displayed epochs. A native-rate nearest-neighbor check supports a step-like C4 excursion in SED 5–10 s (170.6 µV native CAR p2p, 2.45 times neighboring median, median absolute correlation 0.30; maximum native adjacent step 7.0 µV). Its filtered residual maximum was below the 150 µV automated threshold, illustrating why amplitude gating alone is insufficient. EO 95–100 s P1, EO 100–105 s P3, and EO 115–120 s C4 also warranted uncertain-transient review. The four explicitly logged holds are exploratory review decisions, not proven artifacts. [Hold ledger](AWAKE_CONTEXT_REVIEW_HOLDS.csv) includes the rounded native corroboration. Neither C4 nor P3 is removed from the montage.

For transparency, project these four holds onto the 1071 alternate-reference masks only, without changing other cases or primary masks. Hold (rather than definitive reject) means exclude that epoch from candidate selection; no additional neighbor padding is applied to uncertain visual holds. The deterministic [visual-hold overlay](../results/awake_context/visual_hold_sensitivity.csv) still permits a strict 20 s candidate, but **no strict 30 s candidate**. The automatically selected strict 30 s interval must not be treated as accepted; broader non-strict 30 s feasibility remains provisional. Reselected intervals have not undergone complete waveform review. Epoch-budget counts above are automated feasibility prior to the visual overlay, not approved samples. The other subjects' expanded intervals likewise remain subject to visual and expert QC.

**Follow-up:** [epoch-wise PSD reanalysis](EPOCHWISE_PSD_REANALYSIS.md) calculates the spectra for the frozen previous-reference feasible cohort, without merging the separate 1071 sensitivity.

### Reproduce

Use the pinned data acquisition script and baseline aggregates already in the repository. The 23 December reference environment is recorded in [requirements-reference.txt](../requirements-reference.txt), with exact package versions (including transitives) for Linux x86_64 and Python 3.12.16; package hashes and cross-platform installation are not certified.

```bash
python -m pip install -r requirements-reference.txt
python -m pip install --no-deps -e .
python scripts/acquire_data.py --all
python scripts/awake_context_sensitivity.py --subjects 1010 1033 1046 1055 1057 1060 1062 1064 1067 1071 --out results/new/awake-context-v1
python scripts/summarize_awake_context.py --root results/new/awake-context-v1 --out results/new/awake-context-summary-v1
python scripts/plot_awake_context_candidate.py --run-root results/new/awake-context-v1 --subject 1071 --reference extra_reference_sensitivity --policy buffer_outside_awake --duration 30 --out results/new/awake-context-1071-visual-v1
python scripts/check_context_review_holds.py --out results/new/awake-context-1071-visual-v1/native_review.png
python scripts/context_visual_hold_sensitivity.py --root results/new/awake-context-v1 --out results/new/awake-context-summary-v1/visual_hold_sensitivity.csv
python -m unittest discover -s tests -v
```

[Aggregated results](../results/awake_context/) include interval feasibility, training overlap, statuses, source verification, condition QC and epoch-budget feasibility. New outputs must be produced in a fresh directory. All 63 automated tests ran, 62 passed and one private-workbook test skipped.
