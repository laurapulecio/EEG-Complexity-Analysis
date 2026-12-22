# Balanced ocular ICA comparison and ordinal entropy pilot (22 December 2026)

**Exploratory method comparison; no final clean cohort, clinical interpretation or inference.** The user authorized necessary exclusions and continuation. This extends the [residual artifact review](ARTIFACT_REVIEW.md), not the historical result tables. All nine raw input recordings had already been verified against the dataset snapshot; all caches and machine-generated waveforms remain local.

## 1. Fixed exclusions and fit design

- Load the original centered 60 s windows (awake 120–180 s, sed2 0–60 s) from BrainVision, FIR 0.1–30 Hz, 250 Hz. Keep both VEOG and HEOG; EMG is absent in 1046 SED and is never synthesized.
- Reference to the mean of active scalp electrodes. Exclude CP1 for 1010 (near-flat), FCz for 1046 (constant), and provisionally Iz for 1046 (recurrent localized large deflections in the previous review). Iz is excluded across all three conditions, not just sedation, and the other reference variant remains archived. No target electrode is excluded. Iz is a post-hoc, pilot-specific decision, not a universal exclusion rule or independent confirmation of an artifact.
- Exclude visually identified probable events (T8/FT8 jump in 1010 EO; probable muscle event in 1033 EC and localized P1/F5 step-like events in 1033 SED) plus one adjacent 5 s epoch on either side. Continue to hold unresolved raw HF/jump events and non-Iz manual holds. The 1046 EO FC4/FC6 high-frequency event is held. This padding is a conservative heuristic, not a full model of FIR ringing. Ocular advisories are not excluded from ICA training because the ocular activity needs to be present in the training data; they are reassessed after correction. Prior technical failure flags remain.
- Joint spatial ICA fitted per participant, with *equal numbers of eligible 5 s epochs in each condition*. Deterministically sample evenly across available positions. Fit separate first-half and second-half training models and evaluate the other half only; train filtering is done per continuous 60 s signal before collecting training samples. The FIR highpass can transfer signal near a half boundary, so the blocked study is not strictly independent at boundary samples; future validation should use separated buffers/recordings. For the final full-segment candidate, again train on balanced eligible epochs, then apply one model to the complete continuous recording. ICA's spatial fitting can pool training samples; temporal features never concatenate discontinuous pieces or fold-specific reconstructions.
- Picard ICA (20 components, fixed seed 42, extended orthogonal, maximum 1000 iterations), trained on a 1 Hz highpass copy of already 0.1–30 Hz data, applied to the original 0.1–30 Hz reference data. Preserve other PCA dimensions in reconstruction. Numerical identity test with zero removed components: maximum absolute reconstruction differences < 1e-5 µV for all nine models. All converged. Approximate standard 1005 coordinates only, no participant-specific digitization.
- Candidate ocular components must have max absolute training correlation to VEOG or HEOG ≥ 0.35 and frontal/posterior topographic RMS ratio ≥ 1.5. The ratio uses Fp1/Fp2/Fpz/AF3/AF4/AFz vs O1/O2/Oz/PO3/PO4/POz/PO7/PO8. If more than three candidates qualify, hold that fit rather than choose an arbitrary subset; it cannot authorize a full candidate. These numeric thresholds are exploratory, not validated ICA classification. Inspect topographies and example source traces; no muscle ICA component is automatically removed. Joint fitting across states assumes a shared spatial mixing model, which may be imperfect.
- Compare ICA with per-condition ordinary least-squares ocular regression trained on the same balanced eligible training epochs. Use median absolute correlation across five target electrodes and two EOG channels on withheld eligible epochs, plus RMS shifts. Concatenation for the correlation diagnostic only, not temporal metrics. The criterion is evidence of residual EOG association, not neural-signal preservation. ICA may preserve neural variance that OLS removes, and OLS may remove neural activity correlated with EOG.

MNE's [ICA pipeline guidance](https://mne.tools/mne-bids-pipeline/stable/settings/preprocessing/ssp_ica.html) describes fitting a highpassed copy and rank-aware component choice. See [Jung et al. (2000)](https://doi.org/10.1016/S1388-2457(00)00386-2) and [ICA-based artifact detection study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2895624/) for ICA-based artifact separation; this pilot is not a reproduction of their protocols.

## 2. Held-out method comparison

Mean residual EEG–EOG association across evaluable held-out condition/fold diagnostics (descriptive; not independent replicates):

| Subject | Valid condition/fold rows | Recorded scalp average | ICA | OLS |
|---|---:|---:|---:|---:|
| 1010 | 6 | 0.529 | 0.229 | 0.191 |
| 1033 | 3 | 0.565 | 0.224 | 0.268 |
| 1046 | 6 | 0.273 | 0.215 | 0.111 |

For 1033, first-half training flagged four ocular candidates (over the pre-set maximum of three) and did not remove any; those three test rows are labeled in the CSV but excluded from the valid comparison. The other fold had two candidates and the full model three. All other folds had 1–3 components. ICA reduced ocular association relative to the recorded-scalp average in all 15 valid comparisons. OLS had lower residual association than ICA in 10/15 and ICA in 5/15. Full-candidate selected components: 1010 IC0/IC1; 1033 IC0/IC10/IC13; 1046 IC2/IC10/IC19 (component labels are local to each fit, not common across subjects). The 1033 full model is blocked from guarded window export by its invalid held-out fit even though the full fit itself converged. The 1010 maps show frontal and lateral patterns consistent with ocular components; 1033 IC13 and 1046 IC10/IC19 have complex or focal patterns warranting expert confirmation. We do not classify them as definitely ocular from a correlation criterion alone.

ICA's residual association is particularly high compared with OLS in SED for 1010 and 1046. This does not establish that OLS is biologically superior: e.g. in SED 1010 ICA RMS ratios are 0.994/0.976 and OLS 0.895/0.874 relative to average; a smaller correlation may reflect greater removal of common neural variance. 1046 ICA can also increase target RMS in some folds, expected when subtracting correlated projections. Report all variants.

**Decision for the next exploratory feature step:** keep ICA as sensitivity; use revised per-condition OLS for a provisional working candidate given its lower held-out association in the majority of valid comparisons and fewer blocked models. It is not a final protocol. No method selection used an entropy result.

## 3. Strict selection after correction

Refit both full candidate methods on the same balanced eligible samples. Keep prior bad/held epochs (including probable-event neighbor padding), then apply the original all-active-scalp 150 µV peak-to-peak criterion and the same ocular advisory (>100 µV EOG peak-to-peak and >0.5 absolute max target correlation on that EOG). Evaluate same relative matched contiguous 30 s and a separately labeled **20 s exploratory sensitivity** across all three conditions. The latter was fixed before running ICA outputs, not selected based on entropy. Choose closest center, earlier tie. Do not silently substitute other methods, participants or durations.

| Subject | ICA guarded 30 s | ICA guarded 20 s | Revised OLS guarded 30 s | Revised OLS guarded 20 s |
|---|---|---|---|---|
| 1010 | unavailable | unavailable | unavailable | unavailable |
| 1033 | blocked fit | blocked fit | unavailable | 5–25 s |
| 1046 | unavailable | 40–60 s | unavailable | 40–60 s |

Times relative to the original pilot minute. 1010 remains unavailable because seven EC epochs have residual ocular advisories after revised OLS; it is **not permanently removed from the research dataset**. 1033 and 1046 received new local matched 20 s pilot excerpts (5000 samples per condition). ICA 1046 shares the exact 40–60 s interval with OLS, enabling a same-window sensitivity. No subject supports a guarded 30 s interval under these rules. No shorter or unguarded data are substituted for the primary 30 s goal. A guard pass is not definitive artifact-free EEG.

## 4. First temporal feature: permutation entropy

Amplitude-histogram entropy ignores time ordering. Permutation entropy (Bandt–Pompe, [PRL 88 174102](https://doi.org/10.1103/PhysRevLett.88.174102)) estimates the Shannon entropy of ordinal rank patterns in successive delayed vectors, normalized by log2(m!) to lie in [0,1]. It is invariant to strictly monotone amplitude transformations (subject to tie handling), but depends on filtering, autocorrelation, spectral content, sampling, embedding and delay. It is not an isolated measure of consciousness.

Tested m=3,4,5 and delay=1,5,10 samples at 250 Hz (4,20,40 ms); report all combinations without optimizing the result. Illustrative configuration m=4, delay=5, vector span 60 ms. Drop tied vectors (report fraction; flag >5%) and require >=5*m! untied vectors (heuristic, not a precision guarantee). Tests verify zero for strictly increasing series, invariance to affine monotone transformations, higher entropy in shuffled sinusoid than regular sinusoid, and handling ties/short input. No tied patterns in the available pilot rows. 270 OLS feature rows for two participants, 135 ICA sensitivity rows for one participant.

Normalized ordinal entropy, mean across five target channels, m=4 delay=5, matched 20 s:

| Participant / variant | EO | EC | SED |
|---|---:|---:|---:|
| 1033 OLS | 0.953 | 0.936 | 0.954 |
| 1046 OLS | 0.973 | 0.937 | 0.947 |
| 1046 ICA | 0.973 | 0.937 | 0.937 |

For delay 1 (m=4), 1033 OLS: EO 0.535, EC 0.542, SED 0.533; 1046 OLS: EO 0.586, EC 0.529, SED 0.518. At delay 10 (m=4), 1033 OLS: 0.990/0.996/0.996, 1046 OLS: 0.996/0.969/0.982. The metric and ordering are parameter-sensitive; high delays approach saturation in this pilot. The earlier larger amplitude-histogram entropy of SED is not an equivalent temporal result. The small sample (two participants, 20 s per condition) cannot support a group finding; channels are not independent participants. Report no p-values, effect on consciousness, or finalized hypotheses from these outputs. A separate planned, independently justified temporal-feature protocol is still needed for full cohort analysis.

## 5. Reproduce

After the [reference review](VALIDATION_PILOT.md) and [residual review](ARTIFACT_REVIEW.md) outputs are generated, use fresh output directories:

```bash
python -m pip install -e '.[eeg,qc,ica]'
python scripts/prepare_ica_data.py --data-root data/raw --pilot-root results/new/validation-pilot-v1 --subjects 1010 1033 1046 --out results/new/pre-ica-v1
python scripts/ica_pilot.py --pre-root results/new/pre-ica-v1 --pilot-root results/new/validation-pilot-v1 --review-root results/new/residual-review-v1 --annotations docs/ARTIFACT_REVIEW_ANNOTATIONS.csv --subjects 1010 1033 1046 --out results/new/ica-pilot-v1
python scripts/revised_ols_pilot.py --pre-root results/new/pre-ica-v1 --pilot-root results/new/validation-pilot-v1 --review-root results/new/residual-review-v1 --annotations docs/ARTIFACT_REVIEW_ANNOTATIONS.csv --subjects 1010 1033 1046 --out results/new/revised-ols-v1
python scripts/ordinal_pilot.py --root results/new/revised-ols-v1 --subjects 1010 1033 1046 --out results/new/ordinal-ols-pilot-v1
python scripts/ordinal_pilot.py --root results/new/ica-pilot-v1 --subjects 1010 1033 1046 --out results/new/ordinal-ica-pilot-v1
python -m unittest discover -s tests -v
```

Python 3.12.16, MNE 1.13.2, scikit-learn 1.8.0, python-picard 0.8.3. 35 tests passed; private historical workbook test skipped. Dependencies not fully locked. ICA component scores, fit decisions, held-out correlations, eligible epochs, availability, ordinal entropy and plots are local derivative output, not committed. Source and this descriptive report are tracked.

## 6. Remaining gate

The artifact workflow now supports a transparent, conservative exploratory 20 s subset following the user's permission to exclude justified data. However, no guarded 30 s interval and only two OLS pilot subjects pass the 20 s rule. Address risks of residual EOG, filter boundary effects and possible neural signal removal, and predefine independent holdout/QC methods; evaluate more participants independently, then settle a duration, allowed missingness, target parameters and participant-level paired analysis before claiming cohort results. Regenerate PSD/wavelets and scale-specific features only on appropriately defined intervals. Maintain original baseline and amplitude entropy, reference/EOG variants, and all availability records.
