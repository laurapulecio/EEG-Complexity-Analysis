"""Broadband amplitude Shannon entropy on separate, equal-length epochs."""
from dataclasses import dataclass
import numpy as np

from .metrics import pooled_histogram_edges


@dataclass(frozen=True)
class EpochEntropy:
    pooled_bits: float
    mean_epoch_bits: float
    heterogeneity_bits: float
    occupied_bins: int
    sample_count: int
    epoch_bits: tuple


def clean_epochs(epochs):
    x=np.asarray(epochs,dtype=float)
    if x.ndim!=2 or not all(x.shape) or not np.isfinite(x).all():
        raise ValueError("Expected nonempty finite epoch-by-sample grid")
    return x


def standardize_epochs(epochs):
    """Condition-level centering/scaling, not a temporal operation."""
    x=clean_epochs(epochs)
    mu=float(x.mean());sd=float(x.std(ddof=0))
    if sd<=0 or not np.isfinite(sd):raise ValueError("Undefined amplitude standardization")
    return (x-mu)/sd,mu,sd


def shared_edges(groups,bins=100):
    """One common edge range for all supplied groups; no discarded samples."""
    validated=[clean_epochs(g) for g in groups]
    return pooled_histogram_edges(validated,bins=bins)


def count_entropy(counts):
    c=np.asarray(counts,dtype=float)
    if c.ndim!=1 or not np.isfinite(c).all() or np.any(c<0) or c.sum()<=0:
        raise ValueError("Expected nonnegative histogram counts")
    p=c[c>0]/c.sum()
    return float(-np.sum(p*np.log2(p)))


def epoch_shannon(epochs,edges):
    """Count separate epochs and pool counts; never create a stitched signal."""
    x=clean_epochs(epochs);e=np.asarray(edges,dtype=float)
    if e.ndim!=1 or len(e)<3 or not np.isfinite(e).all() or np.any(np.diff(e)<=0):
        raise ValueError("Histogram edges must be strictly increasing and finite")
    counts=np.asarray([np.histogram(row,bins=e)[0] for row in x])
    if not np.all(counts.sum(axis=1)==x.shape[1]):
        raise ValueError("Histogram edges exclude observations")
    h=np.array([count_entropy(c) for c in counts])
    pool=counts.sum(axis=0);pooled=count_entropy(pool);mean=float(h.mean())
    gap=pooled-mean
    if gap < -1e-12:raise ValueError("Histogram mixture violated entropy concavity")
    return EpochEntropy(pooled,mean,max(0.,gap),int(np.count_nonzero(pool)),int(pool.sum()),tuple(h))
