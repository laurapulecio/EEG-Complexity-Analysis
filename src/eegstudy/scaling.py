"""Explicit finite-scale R/S, DFA1 and Higuchi diagnostics; not proof of long memory."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.signal import firwin, fftconvolve, hilbert


@dataclass(frozen=True)
class Fit:
    slope: float
    r2: float
    n: int
    low: int
    high: int


def _vector(x):
    x = np.asarray(x, float)
    if x.ndim != 1 or len(x) < 32 or not np.isfinite(x).all() or np.std(x) <= 0:
        raise ValueError("Expected nonconstant finite vector with at least 32 samples")
    return x


def log_fit(x, y):
    """Slope of log(y) on log(x); no clipping, no statistical inference."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 4 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(x <= 0) or np.any(y <= 0) or np.any(np.diff(x) <= 0):
        raise ValueError("Expected at least four increasing positive coordinates")
    a, b = np.log(x), np.log(y)
    ac, bc = a-a.mean(), b-b.mean()
    slope = np.dot(ac, bc)/np.dot(ac, ac)
    r2 = np.dot(ac, bc)**2/(np.dot(ac, ac)*np.dot(bc, bc)) if np.dot(bc, bc)>0 else float("nan")
    return Fit(float(slope), float(r2), len(x), int(x[0]), int(x[-1]))


def scale_grid(fs, low, high, count=10):
    """Fixed logarithmic grid in seconds rounded to distinct sample counts."""
    if not np.isfinite(fs) or fs <= 0 or not 0 < low < high or count < 4:
        raise ValueError("Invalid scale grid")
    s = np.unique(np.rint(np.geomspace(low*fs, high*fs, count)).astype(int))
    if len(s)<4 or s[0]<4:
        raise ValueError("Insufficient distinct scales")
    return s


def scaling_profile(x, scales, min_blocks=5):
    """One-start nonoverlapping block R/S and DFA1 curve, with actual block counts.
    
    R/S uses sample SD; DFA integrates demeaned input, fits local lines
    then pools residual squares. At least min_blocks complete blocks required.
    """
    x = _vector(x)
    scales = np.asarray(scales)
    if scales.ndim != 1 or np.any(scales != np.rint(scales)) or np.any(np.diff(scales)<=0) or np.any(scales<4) or min_blocks<4:
        raise ValueError("Invalid scales")
    y = np.cumsum(x-x.mean())
    rs, dfa, blocks, valid_counts = [], [], [], []
    for s in scales.astype(int):
        n = len(x)//s
        if n<min_blocks:
            raise ValueError("Insufficient complete blocks at requested scale")
        a = x[:n*s].reshape(n,s)
        c = a-a.mean(axis=1,keepdims=True)
        sd = a.std(axis=1,ddof=1)
        valid = sd>0
        if valid.sum()<min_blocks:
            raise ValueError("Insufficient nonconstant blocks at requested scale")
        rs.append(np.mean(np.ptp(np.cumsum(c[valid],axis=1),axis=1)/sd[valid]))
        b = y[:n*s].reshape(n,s)
        b = b-b.mean(axis=1,keepdims=True)
        t = np.arange(s,dtype=float)-(s-1)/2
        slope = np.sum(b*t,axis=1)/np.dot(t,t)
        dfa.append(np.sqrt(np.mean((b-slope[:,None]*t)**2)))
        blocks.append(n);valid_counts.append(int(valid.sum()))
    return np.asarray(rs),np.asarray(dfa),np.asarray(blocks),np.asarray(valid_counts)


def higuchi_lengths(x,kmax):
    """Higuchi graph length: mean over offsets of (N-1)*sum|diff|/(m_k*k²)."""
    x = _vector(x)
    if int(kmax)!=kmax or kmax<4 or kmax>len(x)//10:
        raise ValueError("Need >=10 samples per stride and >=4 strides")
    n = len(x)
    lengths=[]
    for k in range(1,int(kmax)+1):
        diff=np.abs(x[k:]-x[:-k])
        offset=np.arange(len(diff))%k
        sums=np.bincount(offset,weights=diff,minlength=k)
        counts=np.bincount(offset,minlength=k)
        lengths.append(np.mean((n-1)*sums/(counts*k*k)))
    return np.arange(1,int(kmax)+1),np.asarray(lengths)


def higuchi_fit(k, length):
    fit=log_fit(k,length)
    return Fit(-fit.slope,fit.r2,fit.n,fit.low,fit.high)


@lru_cache(maxsize=32)
def fir_coefficients(fs,low,high):
    """Odd Hamming FIR with duration approximately two cycles at low cutoff."""
    if not 0<low<high<fs/2:
        raise ValueError("Band outside Nyquist")
    order=2*int(np.ceil(fs/low))
    return firwin(order+1,[low,high],pass_zero=False,fs=fs,window="hamming")


def band_and_envelope(x,fs,low,high):
    """Centered finite convolution and FFT Hilbert magnitude; trim downstream."""
    x=_vector(x)
    h=fir_coefficients(fs,low,high)
    if len(h)>len(x):
        raise ValueError("FIR longer than signal")
    b=fftconvolve(x,h,mode="same")
    return b,np.abs(hilbert(b))


def phase_randomized(x,rng):
    """Preserve DFT magnitudes, DC and real Nyquist; randomize other phases."""
    x=_vector(x)
    z=np.fft.rfft(x)
    stop=len(z)-1 if len(x)%2==0 else len(z)
    z[1:stop]=np.abs(z[1:stop])*np.exp(1j*rng.uniform(0,2*np.pi,stop-1))
    return np.fft.irfft(z,n=len(x))


def fractional_gaussian_noise(n,h,rng):
    """Exact finite fGn covariance using a nonnegative circulant embedding.
    
    Embedding c=[gamma(0),...,gamma(n),gamma(n-1),...,gamma(1)].
    FFT-filter real standard Gaussian noise; reject negative eigenvalues.
    """
    if n<32 or not 0<h<1:
        raise ValueError("Invalid fGn parameters")
    k=np.arange(n+1,dtype=float)
    gamma=.5*((k+1)**(2*h)-2*k**(2*h)+np.abs(k-1)**(2*h))
    c=np.r_[gamma,gamma[-2:0:-1]]
    eig=np.fft.fft(c).real
    if eig.min() < -1e-10:
        raise ValueError("Circulant embedding not positive semidefinite")
    return np.fft.ifft(np.sqrt(np.maximum(eig,0))*np.fft.fft(rng.normal(size=2*n))).real[:n]
