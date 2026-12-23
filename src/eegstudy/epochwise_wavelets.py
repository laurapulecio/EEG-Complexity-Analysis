"""Separate-epoch wavelet summaries with explicit finite-support guards."""
from dataclasses import dataclass
import numpy as np

from .time_frequency import dyadic_reconstructions, dwt_core_margin, morlet_intensity


@dataclass(frozen=True)
class DWTComponent:
    low_hz: float
    high_hz: float
    full_ms: float
    core_ms: float
    core_samples: int


def dwt_epoch(x,fs=250.,level=6):
    """Mean squares in volts squared, with exact sum reconstruction check."""
    a=np.asarray(x,float)
    if a.ndim!=1 or len(a)!=round(5*fs):raise ValueError("Expected one complete 5 s epoch")
    margin=dwt_core_margin(level,"db2")
    if 2*margin>=len(a):raise ValueError("No common DWT interior")
    result=dyadic_reconstructions(a,fs,level=level,wavelet="db2")
    err=float(np.max(np.abs(sum(v[2] for v in result.values())-a)))
    tolerance=max(1e-14,float(np.max(np.abs(a)))*1e-10)
    if err>tolerance:raise ValueError("DWT sum reconstruction failed")
    out={}
    for name,(lo,hi,y) in result.items():
        core=y[margin:len(a)-margin]
        out[name]=DWTComponent(lo,hi,float(np.mean(y*y)),float(np.mean(core*core)),len(core))
    return out,err


def supported_core(frequencies,mask,fs,min_cycles=2.):
    """Require at least two complete nominal oscillations in the interior."""
    f=np.asarray(frequencies,float);m=np.asarray(mask,bool)
    if f.ndim!=1 or m.ndim!=2 or m.shape[0]!=len(f) or fs<=0 or min_cycles<=0:
        raise ValueError("Invalid CWT support inputs")
    n=m.sum(axis=1)
    cycles=n*f/fs
    ok=(n>0)&(cycles>=min_cycles)
    return m&ok[:,None],n,cycles,ok


def cwt_epoch(x,fs=250.,frequencies=None,bin_seconds=.1):
    """Masked mean intensity (V²) and fully supported within-epoch time bins.

    Output of unsupported scales is NaN, never zero. All transforms use one
    complete 5-s epoch without stitching or time-aligning distinct recordings.
    """
    a=np.asarray(x,float)
    if a.ndim!=1 or len(a)!=round(5*fs):raise ValueError("Expected one complete 5 s epoch")
    grid=np.unique(np.r_[np.geomspace(.5,30,64),[2.,6.,10.,20.]]) if frequencies is None else np.asarray(frequencies,float)
    f,scales,p,masks=morlet_intensity(a,fs,grid)
    nbin=round(bin_seconds*fs)
    if nbin<1 or len(a)%nbin:raise ValueError("Time-bin size must divide epoch exactly")
    rows={}
    for k,mask in masks.items():
        valid,n,cycles,ok=supported_core(f,mask,fs)
        mean=np.full(len(f),np.nan)
        mean[ok]=(p*valid).sum(axis=1)[ok]/n[ok]
        full_bins=valid.reshape(len(f),-1,nbin).all(axis=2)
        time_mean=p.reshape(len(f),-1,nbin).mean(axis=2)
        time_mean[~full_bins]=np.nan
        rows[k]=dict(mean=mean,time_mean=time_mean,core_samples=n,core_cycles=cycles,supported=ok)
    return f,scales,rows
