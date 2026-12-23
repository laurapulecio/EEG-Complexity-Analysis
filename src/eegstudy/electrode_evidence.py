"""Conservative, explicitly exploratory electrode-locality diagnostics.

Locality is not proof of non-neural origin. These functions do not modify
the original montage or the primary QC masks.
"""
import numpy as np


def nearest_active(coords, active, count=4):
    coords=np.asarray(coords,float);active=np.asarray(active,bool)
    if coords.shape!=(len(active),3) or not np.isfinite(coords).all() or active.sum()<=count:
        raise ValueError("Need finite coordinates and sufficient active channels")
    idx=np.flatnonzero(active)
    return {i:sorted((int(j) for j in idx if j!=i),
                    key=lambda j:(np.linalg.norm(coords[i]-coords[j]),j))[:count] for i in idx}


def local_amplitude(x,index,neighbors):
    """Prior >150µV, >2× neighbor median, |r|<.4 rule on volts."""
    a=np.asarray(x,float);nb=list(neighbors)
    if a.ndim!=2 or len(nb)<1 or index in nb or not np.isfinite(a).all():
        raise ValueError("Invalid electrode comparison")
    ptp=np.ptp(a[[index]+nb],axis=1)*1e6
    den=float(np.median(ptp[1:]))
    ratio=float(ptp[0]/den) if den>0 else float("inf")
    corr=np.abs(np.corrcoef(a[[index]+nb])[0,1:])
    # Require finite comparison rather than treating a flat neighbor as zero r.
    med=float(np.median(corr)) if np.isfinite(corr).all() else float("nan")
    return dict(ptp_uv=float(ptp[0]),ratio=ratio,median_abs_r=med,
                flag=bool(ptp[0]>150 and ratio>2 and np.isfinite(med) and med<.4))


def isolated_jump(steps,index,neighbors,active_indices,fs,threshold_uv=100.,tolerance_s=.002):
    """Describe the largest adjacent step; corroborate spatial isolation.

    'steps' are absolute adjacent-sample differences in microvolts. A local
    advisory additionally requires >4× the median nearest-channel peak and
    no other active scalp/EOG >100µV in ±2ms. Not a clinical classifier.
    """
    a=np.asarray(steps,float);nb=list(neighbors);active=list(active_indices)
    if a.ndim!=2 or a.shape[1]<1 or not np.isfinite(a).all() or np.any(a<0) or fs<=0:
        raise ValueError("Invalid step array")
    if index not in active or index in nb or not set(nb)<=set(active) or not nb:
        raise ValueError("Invalid electrode/neighbor indices")
    k=int(np.argmax(a[index]));peak=float(a[index,k]);w=round(tolerance_s*fs)
    l=max(k-w,0);r=min(k+w+1,a.shape[1])
    other=[i for i in active if i!=index]
    coincident=int((a[other,l:r].max(axis=1)>threshold_uv).sum())
    med=float(np.median(a[nb,l:r].max(axis=1)))
    ratio=peak/med if med>0 else float("inf")
    return dict(sample_index=k+1,peak_step_uv=peak,neighbor_median_step_uv=med,
                neighbor_step_ratio=float(ratio),other_coincident_channels=coincident,
                jump_advisory=bool(peak>threshold_uv),
                isolated_advisory=bool(peak>threshold_uv and ratio>4 and coincident==0))


def recurrent_evidence(rows,min_epochs=3):
    """Condition-specific repeat count; both sources must flag same epoch."""
    if min_epochs<1:raise ValueError("Positive threshold required")
    return dict(local_overlap_epochs=sum(bool(r["pre_local"] and r["post_local"] and r["native_local"]) for r in rows),
                isolated_jump_epochs=sum(bool(r["isolated_jump"]) for r in rows),
                min_epochs=min_epochs)
