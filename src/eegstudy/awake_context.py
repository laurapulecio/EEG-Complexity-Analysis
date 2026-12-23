"""Deterministic center-aligned search helpers; no EEG features."""
import numpy as np

from .artifact_qc import pad_rejections


def center_grid(n_samples, epoch_samples, center_start, expand):
    """Full epochs on the original 12-epoch grid; return starts and signed IDs."""
    n, e, c = n_samples, epoch_samples, center_start
    if e <= 0 or c < 0 or c + 12*e > n:
        raise ValueError("Invalid center excerpt")
    lo, hi = (-(c//e), (n-c)//e) if expand else (0, 12)
    ids = np.arange(lo, hi)
    return c + ids*e, ids


def frozen_log_z(values, center):
    """Reuse the exact center log-median/MAD; hold novel positive zero-MAD values."""
    x = np.asarray(values, float)
    c = np.asarray(center, bool)
    if x.ndim != 2 or c.shape != (len(x),) or c.sum() != 12 or np.any(x < 0) or not np.isfinite(x).all():
        raise ValueError("Invalid frozen HF baseline")
    log = np.log(np.maximum(x, np.finfo(float).tiny))
    med = np.median(log[c], axis=0)
    mad = np.median(np.abs(log[c]-med), axis=0)
    dz = log-med
    z = np.divide(.67449*dz, mad, out=np.zeros_like(log), where=mad>0)
    z[(mad==0)[None,:] & (dz>0) & ~c[:,None]] = np.inf
    return z


def manual_holds(ids, subject, condition, annotations, removed):
    """Map old center-relative reviews onto extended grid without shifting IDs."""
    probable, uncertain = [], []
    for i in ids:
        item = annotations.get((subject, condition, int(i)), {})
        decision = item.get("decision", "")
        probable.append(decision == "reject_probable")
        uncertain.append(decision == "hold_review" and not
                         ("Iz" in removed and item.get("reason", "").startswith("Iz ")))
    return pad_rejections(probable, neighbors=1) | uncertain


def nearest_window(mask, ids, count):
    """Nearest to original recording center (signed epoch midpoint 6), earlier tie."""
    m = np.asarray(mask, bool)
    i = np.asarray(ids, int)
    if m.shape != i.shape or m.ndim != 1 or count <= 0 or np.any(np.diff(i)!=1):
        raise ValueError("Non-contiguous grid or invalid duration")
    candidates = [j for j in range(len(m)-count+1) if m[j:j+count].all()]
    return min(candidates, key=lambda j: (abs(i[j]+count/2-6), i[j])) if candidates else None


def centered_epoch_budget(mask, ids, count):
    """Select separate complete epochs for epoch-wise features, never concatenate."""
    m=np.asarray(mask,bool)
    i=np.asarray(ids,int)
    if m.shape!=i.shape or m.ndim!=1 or count<=0 or np.any(np.diff(i)!=1):
        raise ValueError("Invalid contiguous epoch grid or epoch budget")
    eligible=np.flatnonzero(m)
    if len(eligible)<count:return None
    closest=sorted(eligible,key=lambda j:(abs(i[j]+.5-6),i[j]))[:count]
    return sorted(int(j) for j in closest)
