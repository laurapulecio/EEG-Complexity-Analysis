# Changelog

## 1.0.0 — 2026-12-28

First stable software portfolio release; scientific analysis remains exploratory.

- Document individual academic authorship, dataset attribution, the reproducible main workflow and limitations in the README and citation metadata.
- Add an offline verification command for committed PSD, Shannon, db2 and Morlet tables, shared selections, checksum ledger and historical Hurst discrepancy count.
- Harden wavelet input validation for invalid sampling rates, decomposition levels, frequency grids and fractional-sample time bins. Add two regression tests. Valid scientific settings and archived results are unchanged.
- Prevent historical exports from overwriting existing archived tables; validate all source workbooks before writing and add a regression test.
- Extend ignore rules for local credentials, partial downloads and raw signal file types.
- Preserve the full historical audit trail rather than silently overwriting discrepancies. The author approved publication of the derived tables and MIT licensing of the original software.

## 0.1.0 — private development checkpoint

- Modular signal-processing pipeline with historical-table extraction and tests.
- SHA-256 source manifest, full-cohort feasibility QC and artifact/reference sensitivity pilots.
- Recomputed Welch PSD, histogram Shannon entropy, db2 DWT and complex Morlet CWT on frozen balanced epoch selections.
- Finite-scale scaling diagnostics and historical Hurst reconciliation; no inferential or clinical claims.
