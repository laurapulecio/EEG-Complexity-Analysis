"""Exploratory EOG regression; deliberately separate from the baseline pipeline."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class EOGModel:
    eog_mean: np.ndarray
    coefficients: np.ndarray  # EEG channels x EOG channels, V/V

    def apply(self, eeg, eog):
        eeg, eog = _arrays(eeg, eog)
        if (eeg.shape[0], eog.shape[0]) != self.coefficients.shape:
            raise ValueError("Channel counts differ from fitted model")
        return eeg - self.coefficients @ (eog - self.eog_mean[:, None])

def _arrays(eeg, eog):
    eeg, eog = np.asarray(eeg, dtype=float), np.asarray(eog, dtype=float)
    if eeg.ndim != 2 or eog.ndim != 2 or eeg.shape[1] != eog.shape[1] or eeg.shape[1] < 3:
        raise ValueError("Need aligned channels-by-samples EEG and EOG matrices")
    if not (np.isfinite(eeg).all() and np.isfinite(eog).all()):
        raise ValueError("Nonfinite EEG or EOG")
    if not eeg.shape[0] or not eog.shape[0]:
        raise ValueError("No channels")
    return eeg, eog

def fit_eog_regression(eeg, eog):
    eeg, eog = _arrays(eeg, eog)
    center = eog.mean(axis=1)
    centered = eog-center[:,None]
    scale = centered.std(axis=1)
    if np.any(scale == 0):
        raise ValueError("Constant EOG channel")
    design = centered.T/scale
    coef, _, rank, singular = np.linalg.lstsq(design, (eeg-eeg.mean(axis=1,keepdims=True)).T, rcond=None)
    if rank != eog.shape[0] or singular[0]/singular[-1] > 1e6:
        raise ValueError("EOG design is rank deficient or ill-conditioned")
    return EOGModel(center, coef.T/scale)

def median_abs_eog_correlation(eeg,eog):
    eeg,eog=_arrays(eeg,eog)
    corr=np.corrcoef(np.vstack([eeg,eog]))[:len(eeg),len(eeg):]
    if not np.isfinite(corr).all():
        raise ValueError("Correlation undefined for constant channel")
    return float(np.median(np.abs(corr),axis=0).mean())

def blocked_holdout(eeg,eog):
    """Fit each half, assess on the other; no stitched signal for complexity."""
    eeg,eog=_arrays(eeg,eog)
    mid=eeg.shape[1]//2
    if min(mid,eeg.shape[1]-mid) < 3:
        raise ValueError("Insufficient samples for two-block diagnostic")
    rows=[]
    for train,test in [(slice(0,mid),slice(mid,None)),(slice(mid,None),slice(0,mid))]:
        model=fit_eog_regression(eeg[:,train],eog[:,train])
        before=eeg[:,test]; aux=eog[:,test]; after=model.apply(before,aux)
        rows.append(dict(train_start_sample=train.start,test_start_sample=test.start,
                         median_abs_eog_r_before=median_abs_eog_correlation(before,aux),
                         median_abs_eog_r_after=median_abs_eog_correlation(after,aux),
                         rms_uv_before=float(np.sqrt(np.mean(before**2))*1e6),
                         rms_uv_after=float(np.sqrt(np.mean(after**2))*1e6)))
    return rows
