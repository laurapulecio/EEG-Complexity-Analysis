"""Proposed preprocessing. Actual EEG validation and artifact review are pending."""
import numpy as np
from .config import CHANNELS
from .io import load_selected

def comparable_segment(header, target_fs=250.0, duration_s=60.0):
    """Original-style FIR 0.1–30 Hz, then anti-aliased resampling.

    Use a centered fixed-duration segment; this is a provisional choice,
    not evidence that the segment is artifact-free.
    """
    if target_fs <= 60 or duration_s <= 0:
        raise ValueError("Invalid sampling rate or duration")
    raw = load_selected(header)
    raw.filter(0.1, 30.0, method="fir", fir_design="firwin", verbose="ERROR")
    raw.resample(target_fs, verbose="ERROR")
    n = round(duration_s * raw.info["sfreq"])
    if raw.n_times < n:
        raise ValueError(f"Requested {duration_s}s but recording is shorter")
    start = (raw.n_times - n)//2
    x = raw.get_data(picks=list(CHANNELS), start=start, stop=start+n)
    if not np.isfinite(x).all():
        raise ValueError("Non-finite signal")
    return x, float(raw.info["sfreq"]), start / raw.info["sfreq"]
