"""Deterministic pilot artifact screens and matched contiguous-window selection.

Thresholds are exploratory, never a validated clean-EEG classifier.
"""
import numpy as np

def max_constant_run(x):
    """Longest exactly repeated run in each raw channel, including endpoints."""
    a=np.asarray(x)
    if a.ndim!=2 or not a.shape[1] or not np.isfinite(a).all():
        raise ValueError("Expected nonempty finite channel-by-time array")
    result=[]
    for row in a:
        ends=np.r_[0,np.flatnonzero(np.diff(row)!=0)+1,len(row)]
        result.append(int(np.diff(ends).max()))
    return np.array(result)

def raw_technical_screen(x,fs):
    """Flag exact plateaus >= 0.2 s or <1 uV raw peak-to-peak; jumps advisory."""
    a=np.asarray(x,dtype=float)
    if fs<=0 or a.ndim!=2 or a.shape[1]<2 or not np.isfinite(a).all():
        raise ValueError("Expected finite sampled channel matrix")
    p=np.ptp(a,axis=1)*1e6
    plateau=max_constant_run(a)/fs
    step=np.max(np.abs(np.diff(a,axis=1)),axis=1)*1e6
    return dict(raw_ptp_uv=p,plateau_s=plateau,max_step_uv=step,
        technical_flag=(p<1.)|(plateau>=.2),jump_advisory=(step>100))

def positive_robust_z(values):
    """Within-recording, channelwise positive log-power deviations (advisory)."""
    x=np.asarray(values,dtype=float)
    if x.ndim!=2 or not np.isfinite(x).all() or np.any(x<0):
        raise ValueError("Expected nonnegative finite epochs-by-channels")
    log=np.log(np.maximum(x,np.finfo(float).tiny))
    center=np.median(log,axis=0)
    mad=np.median(np.abs(log-center),axis=0)
    return np.divide(.67449*(log-center),mad,out=np.zeros_like(log),where=mad>0)

def pad_rejections(bad,neighbors=1):
    """Return bad epoch mask plus fixed adjacent epochs; no wrapping."""
    a=np.asarray(bad,dtype=bool)
    if a.ndim!=1 or neighbors<0: raise ValueError("Expected 1D mask and nonnegative padding")
    out=a.copy()
    for k in range(1,min(neighbors,len(a)-1)+1):
        out[k:] |= a[:-k];out[:-k] |= a[k:]
    return out

def common_interval(masks,n_epochs):
    """Closest-to-center fixed contiguous interval accepted in every condition.

    Ties choose earlier. Return (start,stop) indices or None; never concatenate.
    """
    m=np.asarray(masks,dtype=bool)
    if m.ndim!=2 or not m.shape[0] or not 1<=n_epochs<=m.shape[1]:
        raise ValueError("Invalid condition-by-epoch masks or fixed duration")
    joint=np.all(m,axis=0)
    starts=[i for i in range(len(joint)-n_epochs+1) if joint[i:i+n_epochs].all()]
    if not starts:return None
    midpoint=(len(joint)-n_epochs)/2
    start=min(starts,key=lambda i:(abs(i-midpoint),i))
    return start,start+n_epochs

def independent_intervals(masks,n_epochs):
    """Sensitivity only: equal fixed duration, choose each condition's center.

    Never concatenate epochs or adapt the duration by condition. Return all
    intervals only if every condition has a continuous passing interval.
    No alignment across the distinct recordings is asserted.
    """
    m=np.asarray(masks,dtype=bool)
    if m.ndim!=2 or not m.shape[0] or not 1<=n_epochs<=m.shape[1]:
        raise ValueError("Invalid condition-by-epoch masks or duration")
    intervals=[common_interval([row],n_epochs) for row in m]
    return intervals if all(a is not None for a in intervals) else None
