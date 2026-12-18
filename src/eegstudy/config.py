"""Study cohort and provisional analysis parameters."""
SUBJECTS = ("1010", "1033", "1046", "1055", "1057", "1060", "1062", "1064", "1067", "1071")
CHANNELS = ("C3", "C4", "P3", "P4", "Fz")
CONDITIONS = {"EO": "task-awake_acq-EO_eeg", "EC": "task-awake_acq-EC_eeg", "SED": "task-sed2_acq-rest_run-1_eeg"}
BANDS = {"delta": (0.5, 4.0), "theta": (4.0, 8.0), "alpha": (8.0, 12.0), "beta": (13.0, 30.0)}
