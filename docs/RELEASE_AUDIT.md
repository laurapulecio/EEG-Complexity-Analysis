# Release candidate audit — 28 December 2026

## Scope and verdict

The candidate is a reproducible **exploratory research-code portfolio**, not a validated scientific or clinical study. Audited source snapshot: `55d4da5ceb5651292d06c496751911bf2e82e28e` (original private main). The candidate is intentionally kept private on a release branch until its owner confirms publication and licensing.

## Code and reproducibility

- Reconstructed all 172 tracked files from the exact GitHub snapshot and verified the Git blob hashes of the unmodified files; obtained original blobs separately for files being edited.
- Ran a separate clean Linux/Python 3.12.16 virtual environment, installing every package in `requirements-reference.txt` and the editable project. Dependency check succeeded.
- Original test suite: 76 passed, one skipped (private original workbook extraction), 77 total.
- Candidate test suite: 79 passed, one skipped, 80 total. New checks reject invalid sampling rates, invalid decomposition/support parameters and nonintegral time-bin lengths; historical export now prevents overwriting existing tables and validates all sources before creating output.
- Added an offline check: `python scripts/verify_release_tables.py`. It independently regenerates paired/condition summaries using the published participant/channel intermediates, validates source manifest ledger, cohort and selection equality, 270 PSD parity values in each downstream workflow, finite CWT support from synthetic signal, 44/600 historical discrepancy count, and DWT reconstruction ledger. The saved PSD curves and derived wavelet curves are not sufficient to reconstruct raw signals.
- Citation metadata validated against CFF 1.2.0. All seven main SVGs rendered successfully with legible units, axes, support masks and cohort labels. Figures are aggregate descriptive results; no raw signal arrays committed.

## Raw-source replay

Downloaded the selected six participants' 54 BrainVision files from public OpenNeuro storage using the pinned SHA-256 manifest. One initial download did not match; the downloader correctly discarded it, and a retry passed without changing the manifest. All 18 source recordings passed integrity verification.

Re-ran the frozen cohort wavelets independently in the clean reference environment; all six participants reproduced selection/QC and broadband PSD parity. All 745 distinct channel-epochs and 1,490 separate DWT transforms (levels five and six) were reconstructed; max error 1.0842e-13 µV. Primary CWT admits 47/68 frequencies; 2-envelope sensitivity admits 52/68. All 12 regenerated wavelet CSVs matched the committed tables (relative/absolute tolerances 2e-8 accounting for export rounding and numerical noise). Three rendered wavelet figures matched prior renders pixel-for-pixel at 900 px width. The fixed cohort and result values were not changed.

Independently re-ran the frozen cohort Shannon workflow on the same six source participants; all 10 regenerated Shannon CSVs matched at rtol/atol 2e-8, including the historical comparison conditional on the committed historical tables. Both rendered Shannon figures were pixel-identical at 900 px width. The raw result validates the amplitude/standardized contrast under this frozen preprocessing, not a temporal or clinical interpretation.

In addition to the 270 broadband PSD parity comparisons from each downstream replay, performed a separate full epoch-wise PSD replay for subject 1010 (2 s and 5 s estimators, both policies and budgets where available). All 120 per-channel band-power rows, 60 selection rows and nine-file ledger rows matched the archived exports at rtol/atol 2e-8. The complete six-subject per-frequency PSD output was not independently rerun; the other five have broadband parity and recomputed committed summaries.

## Scientific interpretation

- The source has 21 participants, the initial project reviewed ten, and the frozen descriptive analyses include six (stricter five). The final cohort is selection-conditioned. Four nonoverlapping 5 s epochs per condition are not independent subjects.
- PSD power, CWT intensity and DWT RMS are distinct quantities. In PSD, the explicit 12–13 Hz gap is retained alongside the original approximate band convention. CWT support is an operational edge/cycle rule; no unsupported scales are imputed. In DWT, nominal dyadic bands are not physiological frequency bands, and low-frequency approximation RMS cannot resolve slow periods.
- Histogram Shannon measures the marginal amplitude distribution. The large SED–EO contrast nearly vanishes after standardizing the amplitude; it is not evidence of greater temporal complexity.
- Finite-scale R/S, DFA1 and Higuchi are tested on synthetic signals, with descriptive real-data pilots. Historical Hurst has 44 of 600 conflicting comparisons; no forced reconciliation and no final Hurst estimate.
- Remaining: independent EEG artifact/reference review, admissible contiguous windows, inferential protocol and sample-size/uncertainty evaluation. No claim of clinically valid anesthesia or consciousness measurement, causality, statistical population effect or peer-review.

## Security and history

- Enumerated all Git refs at the original snapshot (main only; no tags). Traced all 16 commits to the root, reviewed all 16 recursive Git trees (not truncated), and hash-verified the 224 distinct reachable file blobs, across 172 unique paths. All files are regular Git blobs (no symlinks or submodules).
- All original author/committer email fields use GitHub's noreply identity; no personal email addresses found in the tracked text. No raw .eeg/.vhdr/.vmrk/.fif files, archived original workbooks/manuscript, keys, or private waveform arrays were listed.
- Searched historical text/patches for recognizable GitHub/cloud/API credentials, authorization-header tokens, private keys, credential URLs, literal secret assignments, emails and absolute home paths. No matches. PNG metadata contained only software/DPI; SVGs had no external image URL or script elements.
- Checked absence of releases, pull requests, issues and Actions artifacts accessible via GitHub API before adding this candidate. This is a targeted audit of reachable Git history and visible repository resources, not proof that no secrets exist in hidden/unreachable objects, remote caches or third-party copies. Do not share the original private archive.
- Raw recordings, waveform plots and local intermediates remain ignored and are never pushed. Extended ignore rules for common credentials and raw formats.

## Rights and publication gates

- The owner confirmed the original project was completed and presented individually as an academic assignment at Universidad Nacional de Colombia. README and CFF credit Laura Alejandra Pulecio Barbosa; no institutional endorsement is implied.
- The exact tagged dataset metadata declares CC0 and records the Norwegian ethics approval REK 2015/1520. Cite the dataset DOI and authors separately. OpenNeuro [terms](https://openneuro.org/terms) require appropriate permissions for secondary data analysis and prohibit reidentification. No attempt at reidentification was made; original records remain local.
- UNAL's [Acuerdo 035 de 2003, Article 16](https://unal.edu.co/fileadmin/user_upload/docs/legal.pdf#page=6) and [institutional guidance on copyright](https://laboratorios.unal.edu.co/investigaci%C3%B3n/apoyo-a-la-investigaci%C3%B3n/comit%C3%A9s-asesores/propiedad-intelectual/derechos-de-autor) distinguish individual authorship from patrimonial rights, including formal agreements for student work. Confirm no assignment, financing/confidentiality agreement or other restriction applies. Confirm permission to share historical derived tables and provenance. Do not presume such rights.
- Proposed software license is MIT for original authorized code only; it has not been granted pending owner confirmation. Dataset CC0 is separate from the source code and privately archived materials.
- Next: owner rights/license approval, confirm final name and public sharing scope, finalize version 1.0.0, and explicitly authorize visibility change. No public release or push to main has been made.
