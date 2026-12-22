"""Explicit recorded-scalp reference and continuous-epoch quality diagnostics."""
import numpy as np

def recorded_average_reference(eeg, include=None, implicit_zero=False):
    """Subtract the average of selected recorded EEG electrodes.

    An optional zero represents an unnamed, unrecorded original reference.
    This is a sensitivity variant, not a recovered physical electrode location.
    """
    x=np.asarray(eeg,dtype=float)
    if x.ndim!=2 or not x.size or not np.isfinite(x).all():
        raise ValueError("Expected finite EEG channel × time matrix")
    use=np.ones(x.shape[0],dtype=bool) if include is None else np.asarray(include,dtype=bool)
    if use.shape!=(x.shape[0],) or use.sum()<2:
        raise ValueError("At least two EEG reference channels required")
    ref=np.sum(x[use],axis=0)/(use.sum()+int(implicit_zero))
    return x-ref[None,:]

def contiguous_epochs(eeg,fs,seconds=5):
    """Return disjoint, contiguous epochs without boundary overlap or concatenation."""
    x=np.asarray(eeg,dtype=float)
    n=round(fs*seconds)
    if x.ndim!=2 or n<=0 or x.shape[1]<n or not np.isfinite(x).all():
        raise ValueError("Invalid data or epoch duration")
    k=x.shape[1]//n
    return x[:,:k*n].reshape(x.shape[0],k,n).transpose(1,0,2)

def longest_clean_run(mask):
    """Length in epochs of the longest uninterrupted accepted run."""
    n=best=0
    for accepted in np.asarray(mask,dtype=bool):
        n=n+1 if accepted else 0
        best=max(best,n)
    return best

def auxiliary_types(channel_names):
    """Require both ocular regressors, classify muscle channel only if recorded."""
    names=set(channel_names)
    missing={"VEOG","HEOG"}-names
    if missing:
        raise ValueError(f"Missing required ocular channel(s): {sorted(missing)}")
    return {ch:t for ch,t in {"VEOG":"eog","HEOG":"eog","EMG":"emg"}.items() if ch in names}
