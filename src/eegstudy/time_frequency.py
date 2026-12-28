"""Explicit spectral, dyadic, and time-frequency estimators for pilot excerpts.

No DWT level is treated as an exact physiological EEG band. CWT power is
a scale-normalized coefficient intensity, not a calibrated PSD.
"""
import numpy as np
from scipy.signal import welch
from scipy.integrate import trapezoid
from .config import BANDS

def welch_density(x,fs,seconds=4.):
    """One-sided V²/Hz for input volts; periodic Hann, 50% overlap, no zero padding."""
    x=np.asarray(x,dtype=float)
    if x.ndim!=1 or not np.isfinite(x).all() or not np.isfinite(fs) or fs<=0:
        raise ValueError("Expected finite one-dimensional signal and positive sampling rate")
    n=round(fs*seconds)
    if n<4 or n>len(x):raise ValueError("Invalid Welch window length")
    overlap=n//2
    f,p=welch(x,fs=fs,window="hann",nperseg=n,noverlap=overlap,nfft=n,
              detrend="constant",return_onesided=True,scaling="density",average="mean")
    count=1+(len(x)-n)//(n-overlap)
    return f,p,int(count)

def integrate_density(f,p,low,high):
    """Trapezoidal integration with interpolated exact endpoints."""
    f,p=np.asarray(f,dtype=float),np.asarray(p,dtype=float)
    if f.ndim!=1 or p.shape!=f.shape or len(f)<2 or not np.isfinite(f).all() or not np.isfinite(p).all() or np.any(p<0) or np.any(np.diff(f)<=0):
        raise ValueError("Expected increasing frequency grid and finite nonnegative PSD")
    if not f[0]<=low<high<=f[-1]:raise ValueError("Band outside frequency grid")
    mask=(f>low)&(f<high)
    grid=np.r_[low,f[mask],high]
    values=np.r_[np.interp(low,f,p),p[mask],np.interp(high,f,p)]
    return float(trapezoid(values,grid))

def spectral_band_powers(f,p):
    """Keep historical 12–13 Hz gap explicit, relative to 0.5–30 Hz total."""
    bands={**BANDS,"gap_12_13":(12.,13.),"broadband":(.5,30.)}
    powers={k:integrate_density(f,p,*limits) for k,limits in bands.items()}
    total=powers["broadband"]
    if total<=0:raise ValueError("Nonpositive broadband power")
    return {k:(v,v/total) for k,v in powers.items()}

def dyadic_reconstructions(x,fs,level=8,wavelet="db2"):
    """Symmetric-extension DWT, separate exact-length detail and approximation.

    Return nominal ideal-dyadic bounds, not brick-wall filters.
    """
    import pywt
    x=np.asarray(x,dtype=float)
    if x.ndim!=1 or not len(x) or not np.isfinite(x).all() or not np.isfinite(fs) or fs<=0:
        raise ValueError("Expected finite sampled vector")
    w=pywt.Wavelet(wavelet)
    if not isinstance(level,(int,np.integer)) or not 1<=level<=pywt.dwt_max_level(len(x),w.dec_len):raise ValueError("Invalid level")
    coeff=pywt.wavedec(x,w,mode="symmetric",level=level)
    out={}
    for name,i,lo,hi in [(f"A{level}",0,0.,fs/2**(level+1))]+[
            (f"D{j}",level-j+1,fs/2**(j+1),fs/2**j) for j in range(level,0,-1)]:
        isolated=[np.zeros_like(a) for a in coeff];isolated[i]=coeff[i]
        out[name]=(lo,hi,pywt.waverec(isolated,w,mode="symmetric")[:len(x)])
    return out

def dwt_core_margin(level=8,wavelet="db2"):
    """Conservative analysis+synthesis support-based trimming heuristic, samples."""
    import pywt
    if not isinstance(level,(int,np.integer)) or level<1:
        raise ValueError("DWT level must be a positive integer")
    w=pywt.Wavelet(wavelet)
    return 2*(w.dec_len-1)*(2**level-1)

def morlet_intensity(x,fs,frequencies_hz=None):
    """Complex Morlet (cmor1.5-1.0), scale-normalized coefficient power.

    Returns actual frequency, scales, intensity |CWT|²/scale and conservative
    envelope masks at two/three amplitude e-folding lengths. Not physical PSD.
    """
    import pywt
    x=np.asarray(x,dtype=float)
    f=np.geomspace(.5,30,64) if frequencies_hz is None else np.asarray(frequencies_hz,dtype=float)
    if (x.ndim!=1 or not x.size or not np.isfinite(x).all() or not np.isfinite(fs) or fs<=0
            or f.ndim!=1 or not f.size or not np.isfinite(f).all() or np.any(np.diff(f)<=0)
            or np.any(f<=0) or np.any(f>=fs/2)):
        raise ValueError("Invalid CWT inputs")
    wavelet="cmor1.5-1.0"
    scales=pywt.frequency2scale(wavelet,f/fs)
    c,actual=pywt.cwt(x,scales,wavelet,sampling_period=1/fs,method="fft")
    actual=np.asarray(actual)
    if not np.allclose(actual,f,rtol=1e-6):raise ValueError("CWT frequency mapping differs")
    intensity=np.abs(c)**2/scales[:,None]
    t=np.arange(len(x))
    masks={}
    for k in (2,3):
        edge=np.ceil(k*np.sqrt(1.5)*scales).astype(int)
        masks[k]=(t[None,:]>=edge[:,None])&(t[None,:]<len(x)-edge[:,None])
    return actual,scales,intensity,masks
