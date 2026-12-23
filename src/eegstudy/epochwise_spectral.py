"""Equal-weight nonoverlapping epoch spectra; never concatenate temporal samples."""
import numpy as np

from .time_frequency import welch_density, spectral_band_powers


def epochwise_density(epochs, starts_samples, fs=250., window_s=5.):
    """Return f, epoch-mean density, individual densities and windows per epoch.

    Epochs: (n_epochs, n_channels, n_samples), units volts. Absolute starts
    enforce nonoverlap; gaps are allowed and are never treated as samples.
    """
    x=np.asarray(epochs,dtype=float)
    starts=np.asarray(starts_samples)
    if x.ndim!=3 or not all(x.shape) or not np.isfinite(x).all() or not np.isfinite(fs) or fs<=0:
        raise ValueError("Expected finite, nonempty epoch-by-channel-by-sample grid")
    if starts.shape!=(len(x),) or not np.isfinite(starts).all() or np.any(starts<0) or not np.equal(starts,np.round(starts)).all():
        raise ValueError("Expected nonnegative integer sample starts for every epoch")
    if np.any(np.diff(starts)<x.shape[2]):
        raise ValueError("Epoch starts must be chronological and nonoverlapping")
    if x.shape[2]!=round(5*fs):
        raise ValueError("Expected full 5 s epochs")
    arr=[];grid=None;windows=None
    for ep in x:
        c=[]
        for trace in ep:
            f,p,n=welch_density(trace,fs,seconds=window_s)
            if grid is None:grid=f;windows=n
            if not np.array_equal(grid,f) or windows!=n:raise ValueError("Unequal spectral grids")
            c.append(p)
        arr.append(c)
    stack=np.asarray(arr)
    return grid,stack.mean(axis=0),stack,windows


def band_rows(f, density):
    """Band powers from each channel's mean density, not a mean of epoch ratios."""
    a=np.asarray(density,dtype=float)
    if a.ndim!=2:raise ValueError("Expected channel-by-frequency density")
    return [spectral_band_powers(f,row) for row in a]
