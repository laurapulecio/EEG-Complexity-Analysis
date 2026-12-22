"""Pilot-only ocular regression sensitivity; the original and baseline are unchanged."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import mne
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording, validate_triplet
from eegstudy.pipeline import analyze_segments
from eegstudy.metrics import pooled_histogram_edges, shannon_entropy
from eegstudy.artifacts import fit_eog_regression, blocked_holdout, median_abs_eog_correlation
from eegstudy.spectral import power_spectrum

EOG=("VEOG","HEOG")

def load_segment(header):
    validate_triplet(header)
    names=list(CHANNELS+EOG)
    raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
    if missing:=set(names)-set(raw.ch_names):
        raise ValueError(f"Missing channels: {missing}")
    raw.pick(names).reorder_channels(names).load_data(verbose="ERROR")
    raw.set_channel_types(dict.fromkeys(EOG,"eog"),verbose="ERROR")
    raw.filter(.1,30.,picks=names,method="fir",fir_design="firwin",verbose="ERROR")
    raw.resample(250.,verbose="ERROR")
    n=15000
    if raw.n_times<n: raise ValueError("Recording shorter than 60 s")
    start=(raw.n_times-n)//2
    return raw.get_data(start=start,stop=start+n), float(raw.info["sfreq"]), start/raw.info["sfreq"]

def run(root,subject,out):
    out=Path(out)
    if out.exists(): raise ValueError("Use a fresh output directory")
    before,after,auxiliary={}, {}, {}
    qc=[]
    for c in CONDITIONS:
        data,fs,start=load_segment(find_recording(root,subject,c))
        x,eog=data[:len(CHANNELS)],data[len(CHANNELS):]
        model=fit_eog_regression(x,eog)
        corrected=model.apply(x,eog)
        before[c],after[c],auxiliary[c]=x,corrected,eog
        qc.append(dict(condition=c,start_s=start,fs=fs,samples=x.shape[1],
                       in_sample_median_abs_r_before=median_abs_eog_correlation(x,eog),
                       in_sample_median_abs_r_after=median_abs_eog_correlation(corrected,eog),
                       rms_uv_before=float(np.sqrt(np.mean(x**2))*1e6),
                       rms_uv_after=float(np.sqrt(np.mean(corrected**2))*1e6),
                       peak_uv_before=float(np.max(np.abs(x))*1e6),
                       peak_uv_after=float(np.max(np.abs(corrected))*1e6),
                       coefficients_v_per_v=model.coefficients.tolist(),
                       blocked_holdout=blocked_holdout(x,eog)))
    rows=[]
    edges={ch:pooled_histogram_edges([a[c][i] for a in (before,after) for c in CONDITIONS])
           for i,ch in enumerate(CHANNELS)}
    for variant,segments in [("filter_only",before),("eog_regression",after)]:
        for row in analyze_segments(subject,segments,fs):
            row["variant"]=variant
            row["within_variant_entropy_bits"]=row.pop("amplitude_entropy_bits")
            row["joint_pooled_entropy_bits"]=(shannon_entropy(segments[row["condition"]][CHANNELS.index(row["channel"])],
                            edges[row["channel"]]) if row["band"]=="broadband" else None)
            rows.append(row)
    out.mkdir(parents=True)
    with (out/"metrics.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/"qc.json").write_text(json.dumps(qc,indent=2))
    (out/"run.json").write_text(json.dumps(dict(subject=subject,dataset="ds005620 v1.0.0",
        eeg_channels=CHANNELS,eog_channels=EOG,filter_hz=[.1,30],fs=fs,segment_seconds=60,
        cleaning="centered OLS trained separately per condition; no re-reference; no epoch rejection",
        validation="two non-overlapping halves assess transfer of weights; no stitched series",
        entropy="100 pooled bins common across all conditions and variants within channel; secondary within-variant entropy",
        status="exploratory only; no evidence of artifact-free EEG"),indent=2))
    fig,axs=plt.subplots(2,3,figsize=(13,6),sharex="row",sharey="row",layout="constrained")
    idx=CHANNELS.index("C3"); n=int(5*fs); start=(before["EO"].shape[1]-n)//2
    for j,c in enumerate(CONDITIONS):
        for name,seg,color in [("Filter only",before,"#53647c"),("EOG regression",after,"#0d9488")]:
            axs[0,j].plot(np.arange(n)/fs,seg[c][idx,start:start+n]*1e6,label=name,lw=.9,color=color)
            f,p=power_spectrum(seg[c][idx],fs);mask=(f>=.5)&(f<=30)
            axs[1,j].semilogy(f[mask],p[mask]*1e12,label=name,color=color)
        axs[0,j].set(title=c,xlabel="Time (s)")
        axs[1,j].set(xlabel="Frequency (Hz)")
        for ax in axs[:,j]: ax.grid(alpha=.2)
    axs[0,0].set_ylabel("C3 (µV)");axs[1,0].set_ylabel("PSD (µV²/Hz)")
    axs[0,-1].legend(frameon=False)
    fig.suptitle(f"Subject {subject}: ocular-regression sensitivity (not artifact-validated)")
    fig.savefig(out/"eog_sensitivity.png",dpi=160)
    plt.close(fig)
    print(f"Saved {len(rows)} feature rows and QC to {out}")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--subject",default="1010")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    run(a.data_root,a.subject,a.out)
