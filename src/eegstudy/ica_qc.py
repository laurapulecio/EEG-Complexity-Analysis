"""Deterministic spatial-fit and component-screen helpers for ICA sensitivity."""
import numpy as np

def balanced_epoch_indices(masks,eligible_indices):
    """Equal counts per condition, evenly subsample available training epochs.

    The order is fixed; no feature values enter this selection.
    """
    candidates=[]
    eligible=np.asarray(eligible_indices,dtype=int)
    if eligible.ndim!=1 or not len(eligible) or len(np.unique(eligible))!=len(eligible):
        raise ValueError("Nonempty distinct epoch indices required")
    for mask in masks:
        m=np.asarray(mask,dtype=bool)
        if m.ndim!=1 or np.any(eligible<0) or np.any(eligible>=len(m)):
            raise ValueError("Invalid mask or indices")
        candidates.append(eligible[m[eligible]])
    count=min(map(len,candidates))
    if count<2:raise ValueError("At least two training epochs per condition required")
    return [a[np.rint(np.linspace(0,len(a)-1,count)).astype(int)] for a in candidates]

def ocular_component_scores(sources,eog,maps,front,back):
    """Training EOG correlations and frontal/posterior RMS spatial-map ratio."""
    s=np.asarray(sources,dtype=float);e=np.asarray(eog,dtype=float);a=np.asarray(maps,dtype=float)
    if s.ndim!=2 or e.shape!=(2,s.shape[1]) or a.ndim!=2 or a.shape[1]!=s.shape[0]:
        raise ValueError("Incompatible ICA, EOG and topography shapes")
    if not all(np.isfinite(i).all() for i in (s,e,a)):raise ValueError("Nonfinite input")
    r=np.abs(np.corrcoef(np.vstack([s,e]))[:len(s),len(s):])
    f=np.sqrt(np.mean(a[front]**2,axis=0));p=np.sqrt(np.mean(a[back]**2,axis=0))
    ratio=np.divide(f,p,out=np.full_like(f,np.inf),where=p>0)
    return r,ratio

def select_ocular_components(correlations,ratios,correlation_threshold=.35,frontal_ratio=1.5,max_components=3):
    """Conservative exploratory rule; too many candidates requires review."""
    r=np.asarray(correlations);z=np.asarray(ratios)
    if r.ndim!=2 or r.shape[1]!=2 or z.shape!=(r.shape[0],):raise ValueError("Invalid scores")
    candidates=np.flatnonzero((np.max(r,axis=1)>=correlation_threshold)&(z>=frontal_ratio)).tolist()
    return candidates, len(candidates)<=max_components
