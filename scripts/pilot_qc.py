"""Generate exploratory, local-only QC for the equal-duration pilot."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording, validate_triplet
import mne
from eegstudy.preprocessing import comparable_segment
from eegstudy.spectral import power_spectrum, dwt_details, morlet_cwt

COLORS = {"EO": "#2474B5", "EC": "#DB8525", "SED": "#7451A8"}

def run(root, subject, out):
    out = Path(out)
    if out.exists():
        raise ValueError("Use a new output directory")
    out.mkdir(parents=True)
    segments = {}
    descriptors = []
    common_mode_checks = []
    for condition in CONDITIONS:
        header = find_recording(root, subject, condition)
        info = validate_triplet(header)
        raw = mne.io.read_raw_brainvision(str(header), preload=False, verbose="ERROR")
        names = list(CHANNELS)+[ch for ch in ("VEOG","HEOG","EMG") if ch in raw.ch_names]
        raw.pick(names).reorder_channels(names).load_data(verbose="ERROR")
        annotations = list(raw.annotations.description)
        types = raw.get_channel_types()[:len(CHANNELS)]
        raw.filter(.1,30.,method="fir",fir_design="firwin",picks=names,verbose="ERROR")
        raw.resample(250.,verbose="ERROR")
        n=15000
        start_aux=(raw.n_times-n)//2
        aux=raw.get_data(start=start_aux,stop=start_aux+n)
        corr=np.corrcoef(aux)
        common_mode_checks.append(dict(
            condition=condition,
            median_eeg_pair_r=float(np.median(corr[:5,:5][np.triu_indices(5,1)])),
            **{f"median_eeg_to_{name}_r":float(np.median(corr[:5,k])) if name in names else None
               for name,k in [(name,names.index(name) if name in names else 0) for name in ("VEOG","HEOG","EMG")]},
            all_five_abs_above_150uv_percent=float(100*np.mean(np.all(abs(aux[:5])>150e-6,axis=0)))
        ))
        del raw
        x, fs, start = comparable_segment(header)
        segments[condition] = x
        for ch, channel_type, signal in zip(CHANNELS, types, x):
            uv = signal*1e6
            descriptors.append(dict(condition=condition, channel=ch, channel_type=channel_type,
                full_duration_s=info["duration_seconds"], original_sampling_hz=info["sampling_hz"],
                selected_start_s=start, selected_duration_s=len(uv)/fs, sampling_hz=fs,
                annotations=";".join(sorted(set(annotations))), rms_uv=np.sqrt(np.mean(uv**2)),
                peak_abs_uv=np.max(np.abs(uv)), p99_abs_uv=np.percentile(np.abs(uv),99),
                flagged_artifacts="not assessed"))
    with (out/"qc_metrics.csv").open("w", newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(descriptors[0]))
        writer.writeheader(); writer.writerows(descriptors)
    (out/"common_mode_checks.json").write_text(json.dumps(common_mode_checks,indent=2))
    fig, axes = plt.subplots(1,len(CHANNELS),figsize=(14,3.9),sharey=True,layout="constrained")
    for i,(ch,ax) in enumerate(zip(CHANNELS,axes)):
        for condition in CONDITIONS:
            f,p=power_spectrum(segments[condition][i],fs)
            mask=(f>=0.5)&(f<=30)
            ax.semilogy(f[mask],p[mask]*1e12,color=COLORS[condition],label=condition)
        ax.set(title=ch,xlabel="Frequency (Hz)")
        ax.grid(alpha=.2)
    axes[0].set_ylabel("PSD (µV²/Hz)")
    axes[-1].legend(frameon=False)
    fig.suptitle(f"Subject {subject} | Welch PSD | exploratory, not artifact-reviewed")
    fig.savefig(out/"welch_psd.png",dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(len(CHANNELS),len(CONDITIONS),figsize=(13,8),sharex=True,sharey=True,layout="constrained")
    n=int(5*fs); start=(segments["EO"].shape[1]-n)//2
    for i,ch in enumerate(CHANNELS):
        for j,condition in enumerate(CONDITIONS):
            ax=axes[i,j]
            ax.plot(np.arange(n)/fs,segments[condition][i,start:start+n]*1e6,color=COLORS[condition],lw=.7)
            if i==0: ax.set_title(condition)
            if j==0: ax.set_ylabel(ch+" (µV)")
            if i==len(CHANNELS)-1: ax.set_xlabel("Time within excerpt (s)")
            ax.grid(alpha=.2)
    fig.suptitle(f"Subject {subject} | centered 5 s excerpt of 60 s segment | not artifact-reviewed")
    fig.savefig(out/"signal_excerpt.png",dpi=160)
    plt.close(fig)
    # Wavelets are exploratory visual checks, not defined as estimator bands.
    fig,axes=plt.subplots(2,3,figsize=(12,6),layout="constrained")
    for j,condition in enumerate(CONDITIONS):
        signal=segments[condition][CHANNELS.index("C3"),start:start+n]
        details=dwt_details(signal,fs,level=6)
        axes[0,j].plot(np.arange(n)/fs,details[4][2]*1e6,color=COLORS[condition],lw=.8)
        lo,hi,_=details[4]
        axes[0,j].set(title=f"{condition} D4: {lo:.2f}–{hi:.2f} Hz",xlabel="Time (s)",ylabel="µV")
        coeff,f=morlet_cwt(signal,fs,frequencies_hz=np.geomspace(.5,30,48))
        axes[1,j].pcolormesh(np.arange(n)/fs,f,np.abs(coeff*1e6)**2,shading="auto",cmap="magma")
        axes[1,j].set(title=f"{condition} Morlet (individual color scale)",yscale="log",xlabel="Time (s)",ylabel="Frequency (Hz)")
    fig.suptitle(f"Subject {subject} | C3 wavelet checks | edge effects not excluded")
    fig.savefig(out/"wavelet_checks.png",dpi=160)
    plt.close(fig)
    print(f"QC outputs: {out}")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root",type=Path,required=True)
    ap.add_argument("--subject",default="1010")
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    run(a.data_root,a.subject,a.out)
