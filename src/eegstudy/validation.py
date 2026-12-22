"""Conservative pilot QC; flags are not evidence of artifact-free EEG."""
import numpy as np
from .reference import contiguous_epochs, longest_clean_run

def channel_screen(eeg):
    """Screen low-variance channels on pre-reference FIR signals in volts.

    The near-flat rule requires both small absolute SD and small relative SD.
    Log-RMS outliers are advisory; no high-amplitude channel is automatically excluded.
    """
    x=np.asarray(eeg,dtype=float)
    if x.ndim!=2 or x.shape[0]<2 or x.shape[1]<2 or not np.isfinite(x).all():
        raise ValueError("Expected finite channels-by-time matrix")
    sd=x.std(axis=1)*1e6
    ptp=np.ptp(x,axis=1)*1e6
    rms=np.sqrt(np.mean(x*x,axis=1))*1e6
    median=float(np.median(sd))
    ratio=sd/median if median>0 else np.full_like(sd,np.inf)
    log=np.log(np.maximum(rms,np.finfo(float).tiny))
    mad=np.median(np.abs(log-np.median(log)))
    z=.67449*(log-np.median(log))/mad if mad>0 else np.zeros_like(log)
    return dict(sd_uv=sd,ptp_uv=ptp,rms_uv=rms,sd_ratio=ratio,log_rms_z=z,
                technical_flag=(ptp<1.)|((sd<1.)&(ratio<.05)),advisory_flag=np.abs(z)>5)

def fixed_window_qc(eeg,fs,target,include,threshold):
    """Screen disjoint 5 s epochs; retain decisions without stitching."""
    p=np.ptp(contiguous_epochs(eeg,fs),axis=2)*1e6
    target_ok=(p[:,target]<=threshold).all(axis=1)
    scalp_ok=(p[:,include]<=threshold).all(axis=1)
    return target_ok,scalp_ok

def contiguous_window_summary(mask,epoch_seconds=5):
    mask=np.asarray(mask,dtype=bool)
    if mask.ndim!=1: raise ValueError("Expected a 1D mask")
    return dict(accepted_epochs=int(mask.sum()),n_epochs=len(mask),
                longest_contiguous_s=int(epoch_seconds*longest_clean_run(mask)))
