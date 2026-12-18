"""Exploratory, deterministic complexity metrics. No EEG-specific interpretation implied."""
from dataclasses import dataclass
import numpy as np
from scipy.stats import linregress


@dataclass(frozen=True)
class ScalingEstimate:
    exponent: float
    r_squared: float
    n_scales: int


def pooled_histogram_edges(signals, bins=100):
    """Common edges within a subject/channel across conditions, with no silent clipping."""
    arrays = [np.asarray(s, dtype=float).ravel() for s in signals]
    if not arrays or any(a.size == 0 or not np.isfinite(a).all() for a in arrays):
        raise ValueError("Signals must be nonempty and finite")
    if bins < 2:
        raise ValueError("At least two bins required")
    low = min(a.min() for a in arrays)
    high = max(a.max() for a in arrays)
    if low == high:
        width = max(abs(low), 1.0) * 1e-6
        low, high = low-width, high+width
    return np.linspace(low, high, bins+1)


def shannon_entropy(signal, edges):
    """Histogram amplitude entropy in bits (not temporal/sequence entropy)."""
    x = np.asarray(signal, dtype=float)
    edges = np.asarray(edges, dtype=float)
    if x.ndim != 1 or not len(x) or not np.isfinite(x).all():
        raise ValueError("Signal must be a finite, nonempty vector")
    counts, _ = np.histogram(x, bins=edges)
    if counts.sum() != len(x):
        raise ValueError("Histogram edges exclude observations")
    p = counts[counts > 0] / counts.sum()
    return float(-np.sum(p * np.log2(p)))


def log_scales(n, minimum=16, maximum=None, count=12):
    """Scales with at least four full blocks at each size."""
    maximum = min(n//4, maximum if maximum is not None else n//4)
    if minimum < 4 or maximum <= minimum:
        raise ValueError("Insufficient samples for multiscale estimation")
    return np.unique(np.geomspace(minimum, maximum, count).astype(int))


def _scaling(signal, scales, method):
    x = np.asarray(signal, dtype=float)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Signal must be a finite vector")
    if x.size < 32 or np.std(x) == 0:
        raise ValueError("Scaling estimate undefined for short/constant signal")
    yy, xx = [], []
    integrated = np.cumsum(x-x.mean()) if method == "dfa" else None
    for s in sorted(set(int(a) for a in scales)):
        if s < 4 or x.size//s < 4:
            continue
        nw = x.size//s
        if method == "rs":
            blocks = x[:nw*s].reshape(nw, s)
            sigma = blocks.std(axis=1, ddof=1)
            dev = np.cumsum(blocks-blocks.mean(axis=1, keepdims=True), axis=1)
            span = np.ptp(dev, axis=1)
            valid = sigma > 0
            value = np.mean(span[valid]/sigma[valid]) if valid.any() else np.nan
        else:
            blocks = integrated[:nw*s].reshape(nw, s)
            t = np.arange(s, dtype=float)
            t -= t.mean()
            centered = blocks-blocks.mean(axis=1, keepdims=True)
            slope = centered @ t / (t @ t)
            detrended = centered-slope[:,None]*t
            value = np.sqrt(np.mean(detrended**2))
        if np.isfinite(value) and value > 0:
            xx.append(s); yy.append(value)
    if len(xx) < 4:
        raise ValueError("At least 4 usable scales required")
    fit = linregress(np.log(xx), np.log(yy))
    return ScalingEstimate(float(fit.slope), float(fit.rvalue**2), len(xx))


def hurst_rs(signal, scales=None):
    """R/S slope across multiple window sizes; not the legacy one-scale ratio."""
    return _scaling(signal, log_scales(len(signal)) if scales is None else scales, "rs")


def dfa(signal, scales=None):
    """First-order detrended fluctuation scaling exponent (distinct from Hurst in general)."""
    return _scaling(signal, log_scales(len(signal)) if scales is None else scales, "dfa")


def legacy_rs(signal):
    """Exact mathematical form of the original one-scale estimator for comparison."""
    x = np.asarray(signal, dtype=float)
    if x.size < 2 or not np.isfinite(x).all() or x.std() == 0:
        raise ValueError("Invalid signal for legacy R/S")
    return float(np.log(np.ptp(np.cumsum(x-x.mean()))/x.std())/np.log(x.size))
