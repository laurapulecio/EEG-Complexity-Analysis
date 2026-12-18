# Local EEG data (not included)

Get ds005620 v1.0.0 from OpenNeuro and preserve the directory layout. The inventory command finds exact BrainVision header filenames recursively and checks that the referenced raw and marker files exist.

Cohort: 1010, 1033, 1046, 1055, 1057, 1060, 1062, 1064, 1067, 1071.

Expected recording names:
- sub-1010_task-awake_acq-EO_eeg.vhdr
- sub-1010_task-awake_acq-EC_eeg.vhdr
- sub-1010_task-sed2_acq-rest_run-1_eeg.vhdr

Replace 1010 with each cohort member. The paired .eeg and .vmrk filenames are read from the header rather than assumed. The audit found nominal 5 kHz sampling, 300 s awake and 60 s sedated files (64 or 65 acquisition channels). Verify actual dataset contents before relying on these expectations.

A byte-size check does not prove file integrity, recording quality or identity. Compare source checksums if available; inspect metadata, channel types, reference, events and signal quality. Do not commit raw data, and review the dataset's terms before sharing derived files.
