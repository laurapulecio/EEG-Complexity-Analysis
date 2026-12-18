"""Proposed reanalysis; never overwrite archived observations."""
import csv
import json
from pathlib import Path
import platform
from importlib.metadata import version
import numpy as np
import scipy
from scipy.integrate import trapezoid
from .config import CHANNELS, CONDITIONS, BANDS
from .io import find_recording
from .preprocessing import comparable_segment
from .metrics import pooled_histogram_edges, shannon_entropy, hurst_rs, dfa, legacy_rs, log_scales
from .spectral import power_spectrum, bandpass

def analyze_segments(subject, segments, fs):
    """Analyze equal-length arrays in volts, indexed by condition then channel."""
    if set(segments) != set(CONDITIONS):
        raise ValueError("All three conditions are required")
    shapes = {np.asarray(s).shape for s in segments.values()}
    if len(shapes) != 1 or next(iter(shapes))[0] != len(CHANNELS):
        raise ValueError("Expected equal-length arrays with the five study channels")
    rows = []
    for idx, channel in enumerate(CHANNELS):
        edges = pooled_histogram_edges([segments[c][idx] for c in CONDITIONS])
        for condition in CONDITIONS:
            x = segments[condition][idx]
            f, p = power_spectrum(x, fs)
            base = dict(subject=subject, condition=condition, channel=channel)
            for name, bounds in {"broadband": (0.5,30.), **BANDS}.items():
                low, high = bounds
                mask = (f >= low) & (f <= high)
                signal = x if name == "broadband" else bandpass(x, fs, low, high)
                scales = log_scales(len(signal), minimum=round(fs*0.25), maximum=round(fs*10), count=16)
                rs, df = hurst_rs(signal, scales), dfa(signal, scales)
                rows.append(dict(**base, band=name,
                                 amplitude_entropy_bits=shannon_entropy(x, edges) if name=="broadband" else None,
                                 rs_slope=rs.exponent, rs_r2=rs.r_squared, rs_n_scales=rs.n_scales,
                                 dfa_slope=df.exponent, dfa_r2=df.r_squared, dfa_n_scales=df.n_scales,
                                 legacy_rs_one_scale=legacy_rs(signal),
                                 band_power_v2=float(trapezoid(p[mask], f[mask]))))
    return rows

def run(root, subjects, out):
    out = Path(out)
    if out.exists():
        raise ValueError("Output directory already exists; choose a fresh path")
    rows, segments_used = [], []
    for subject in subjects:
        segments = {}
        for condition in CONDITIONS:
            header = find_recording(root, subject, condition)
            x, fs, start = comparable_segment(header)
            segments[condition] = x
            segments_used.append(dict(subject=subject, condition=condition, source=header.name,
                                      start_s=start, duration_s=x.shape[1]/fs, sampling_hz=fs))
        rows.extend(analyze_segments(subject, segments, fs))
        print(f"Processed {subject}")
    out.mkdir(parents=True, exist_ok=False)
    with (out/"exploratory_metrics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    manifest = dict(status="exploratory, not artifact-reviewed", dataset="ds005620 v1.0.0",
                    subjects=list(subjects), channels=list(CHANNELS), segments=segments_used,
                    bands_hz=BANDS, histogram_bins=100, welch_window_s=4,
                    scaling_window_s=[0.25,10], python=platform.python_version(),
                    numpy=np.__version__, scipy=scipy.__version__, mne=version("mne"))
    (out/"run.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
