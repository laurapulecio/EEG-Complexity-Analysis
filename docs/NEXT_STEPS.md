# Release checklist

- [x] Preserve primary original scripts, report and numeric result workbooks.
- [x] Normalize historical observations and preserve row-level provenance.
- [x] Build modular candidate analysis and test core numerical functions with synthetic signals.
- [ ] Recover the complete versioned source dataset; review license/citations.
- [ ] Install MNE and PyWavelets; run full tests.
- [ ] Pilot: all three recordings for subject 1010; verify channels, units and filter behavior, inspect raw and processed traces, check events/referencing and artifacts.
- [ ] Agree on scientifically justified segment selection, band definitions and entropy/scaling parameters; add sensitivity checks.
- [ ] Regenerate wavelet plots and PSD; compare the corrected analysis to archived results without replacing the latter.
- [ ] Run all ten subjects and create subject-level paired statistical comparisons (avoid pseudoreplication of channels); quantify uncertainty and multiplicity.
- [ ] Resolve 44 manuscript versus workbook differences in old Hurst table.
- [ ] Add clean figures, methods, limitations, citations, dependency lock and a runnable example.
- [ ] Review the private archive for demographics, other personal content, third-party material and attribution; exclude unapproved files from public version.
- [x] Create a private working repository named EEG-Complexity-Analysis.
- [ ] Choose license with Laura; make public only after review.
