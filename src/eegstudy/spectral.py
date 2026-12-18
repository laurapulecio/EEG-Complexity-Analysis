"""Spectral estimation and wavelet helpers."""
import numpy as np
from scipy.signal import welch, butter, sosfiltfilt


def power_spectrum(signal, fs, segment_seconds=4.0):
    """Welch estimate: four-second windows give nominal 0.25 Hz spacing."""
    n = round(fs*segment_seconds)
    if len(signal) < n or n < 4:
        raise ValueError("Signal shorter than requested Welch segment")
    return welch(signal, fs=fs, nperseg=n, noverlap=n//2, detrend="constant")


def bandpass(signal, fs, low, high, order=4):
    if not 0 < low < high < fs/2:
        raise ValueError("Band must lie inside (0, Nyquist)")
    return sosfiltfilt(butter(order, (low, high), btype="bandpass", fs=fs, output="sos"), signal)


def dwt_details(signal, fs, wavelet="db2", level=6):
    """Return exact-length detail reconstructions with nominal dyadic frequency bounds."""
    import pywt
    x = np.asarray(signal, dtype=float)
    if level > pywt.dwt_max_level(len(x), pywt.Wavelet(wavelet).dec_len):
        raise ValueError("Requested DWT level too deep")
    coeff = pywt.wavedec(x, wavelet, level=level)
    output = {}
    for j in range(1, level+1):
        # wavedec order: [cA_level, cD_level, ..., cD_1]
        index = level-j+1
        isolated = [np.zeros_like(a) for a in coeff]
        isolated[index] = coeff[index]
        output[j] = (fs/2**(j+1), fs/2**j, pywt.waverec(isolated, wavelet)[:len(x)])
    return output


def morlet_cwt(signal, fs, frequencies_hz=None, wavelet="cmor1.5-1.0"):
    """CWT scales derived explicitly from the desired physical frequencies."""
    import pywt
    f = np.geomspace(0.5, 30, 48) if frequencies_hz is None else np.asarray(frequencies_hz, dtype=float)
    if np.any(f <= 0) or np.any(f >= fs/2):
        raise ValueError("Wavelet frequencies must lie inside (0, Nyquist)")
    scales = pywt.central_frequency(wavelet)*fs/f
    return pywt.cwt(signal, scales, wavelet, sampling_period=1/fs)
