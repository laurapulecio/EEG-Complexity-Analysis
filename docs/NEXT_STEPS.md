# Release checklist

- [x] Preserve primary original scripts, report and numeric result workbooks.
- [x] Normalize historical observations and preserve row-level provenance.
- [x] Build modular candidate analysis and test core numerical functions with synthetic signals.
- [x] Verify CC0 from source metadata; create a version-pinned manifest for all 30 target recordings.
- [ ] Acquire all 30 recordings (only the pilot is downloaded so far); complete citation review.
- [x] Install MNE and PyWavelets; run available core and wavelet tests (private workbook test skipped in repository copy).
- [x] Pilot: acquire and verify all three recordings for subject 1010; execute the draft pipeline and generate diagnostic figures.
- [x] Confirm source-paper ocular-regression method and run the separate subject-1010 EOG sensitivity check.
- [x] Compare full recorded-scalp reference, inspect representative traces, flag CP1 in sedation, check reference exclusions and held-out ocular regression, and test balanced AutoReject and fixed amplitude screens in subject 1010.
- [ ] Confirm channel-level quality rules and reference convention, validate residual artifact handling across conditions/subjects; do not adopt pilot AutoReject (all SED epochs rejected). Resolve a balanced, continuous-window strategy before cohort inference.
- [ ] Agree on scientifically justified segment selection, band definitions and entropy/scaling parameters; add sensitivity checks.
- [ ] Regenerate wavelet plots and PSD; compare the corrected analysis to archived results without replacing the latter.
- [ ] Run all ten subjects and create subject-level paired statistical comparisons (avoid pseudoreplication of channels); quantify uncertainty and multiplicity.
- [ ] Resolve 44 manuscript versus workbook differences in old Hurst table.
- [ ] Add clean figures, methods, limitations, citations, dependency lock and a runnable example.
- [ ] Review the private archive for demographics, other personal content, third-party material and attribution; exclude unapproved files from public version.
- [x] Create a private working repository named EEG-Complexity-Analysis.
- [ ] Choose license with Laura; make public only after review.
