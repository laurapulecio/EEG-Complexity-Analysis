# Public portfolio release checkpoint — 23 December 2026

The reanalysis has reached a useful **exploratory research-code portfolio** checkpoint. Scientific validation and reproduction of every original historical estimator are different goals and remain incomplete. Do not present the project as a validated anesthesia/consciousness biomarker or a peer-reviewed replication.

## Completed technical checks

- [x] Version-pinned public source dataset citation and SHA-256 manifest; all 90 target recording files previously verified. Source metadata is cited as CC0 in [data instructions](../data/README.md).
- [x] Frozen QC feasibility for all ten participants; exclusions and review holds documented. Balanced exploratory PSD, histogram Shannon, db2 and Morlet analysis using six provisional subjects (five under stricter selection), with no new outcome-based exclusions.
- [x] Wavelet recalc checked 54 source files, exact accepted epochs, 270 PSD channel parity values and 1,490 numerical DWT reconstructions. Three aggregate wavelet plots and method/support limitations are documented.
- [x] Reference suite: 76 passing tests, one skipped private workbook extraction check (77 total); commands and package versions provided. Not a clean cross-platform independent replication.
- [x] Reviewed changed paths across all 15 pre-wavelet commits on main (151 distinct paths). No raw BrainVision/FIF recordings, private archive, original workbook/manuscript, individual scalogram arrays or historical-figure paths were listed. Basic regex checks of available textual patches found no recognizable credential tokens, email addresses or personal absolute home-directory paths after excluding BIDS task-name false positives. This is a targeted technical check, **not a comprehensive privacy, rights, secrets, branch or history audit**; review commit author metadata, any other branches and the actual content before public exposure.
- [x] New wavelet outputs are compact aggregate features, masked group figures, reproducible code and verification/selection tables. Local wavelet arrays and raw data stay ignored.

## Owner decisions before visibility change

- [x] Author confirmed sole academic authorship, no signed restrictive agreement, and permission to publish the derived results and provenance. The CC0 source dataset remains distinct.
- [x] Author selected MIT for original software; the dataset and private archive are separate.
- [x] Source citation and terms documented, targeted history/security review completed, and author explicitly approved public visibility.
- [x] README updated for the public exploratory v1.0.0 software release.

## Scientific work that remains open even after a portfolio release

- Independent review of artifact decisions, references, ocular modeling, training-context overlap and holds. No final cohort selection protocol or inferential plan.
- Historical Hurst tables remain discrepant (44 of 600 compared cells); synthetic and short pilot checks are not proof of long-memory estimation. Five-second disjoint epochs are not suitable replacements for long contiguous segments.
- Wavelet scale support and nominal dyadic components are not hard EEG bands, and low-frequency approximations are not resolved spectral peaks. No claim of equivalence to the historical code or causal physiological interpretation.

Suggested release wording: "Exploratory EEG signal processing and complexity analysis — reproducible, QC-aware descriptive reanalysis of a public propofol dataset, with documented limitations and historical-result reconciliation."

## Release candidate audit (28 December 2026)

See [release audit](RELEASE_AUDIT.md). The original author confirmed individual authorship. The release audit documents citation, hardening, and independently reproduced wavelets and Shannon. On 28 December 2026 the author confirmed no signed restrictive agreement, approved sharing derived outputs under the stated scope, selected MIT for original code, and authorized public visibility.
