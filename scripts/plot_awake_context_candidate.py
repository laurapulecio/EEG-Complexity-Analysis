"""Locally reconstruct and plot a passing context candidate, verifying its QC ledger.

No waveforms are saved to version control; visual review is not artifact certification.
"""
import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd

from eegstudy.config import CONDITIONS, CHANNELS
from eegstudy.io import find_recording, validate_triplet
from eegstudy.reference import auxiliary_types, recorded_average_reference
from eegstudy.artifacts import fit_eog_regression
from awake_context_sensitivity import FS, N, reference_config
from ica_pilot import grab


def plot_candidate(data_root, run_root, baseline, review, subject, reference, policy, duration, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root=run_root/f"sub-{subject}"
    intervals=pd.read_csv(root/"intervals.csv",dtype={"subject":str})
    rows=intervals[(intervals.reference==reference)&(intervals.policy==policy)&(intervals.duration_s==duration)]
    if len(rows)!=1 or not rows.iloc[0].all_conditions_available:raise ValueError("No passing matched candidate")
    window=rows.iloc[0]
    ledger=pd.read_csv(root/"epoch_qc.csv",dtype={"subject":str})
    ledger=ledger[ledger.reference==reference]
    b=pd.read_csv(baseline/"subject_availability.csv",dtype={"subject":str},keep_default_na=False)
    r=pd.read_csv(review/"candidate_summary.csv",dtype={"subject":str},keep_default_na=False)
    _,removed=reference_config(subject,b,r)[reference]
    out.mkdir(parents=True,exist_ok=False)
    for cond in CONDITIONS:
        header=find_recording(data_root,subject,cond);validate_triplet(header)
        raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
        raw.set_channel_types(auxiliary_types(raw.ch_names),verbose="ERROR")
        names=[c for c,t in zip(raw.ch_names,raw.get_channel_types()) if t=="eeg"]
        picks=names+["VEOG","HEOG"]
        raw.pick(picks).reorder_channels(picks).load_data(verbose="ERROR")
        raw.filter(.1,30.,picks=picks,method="fir",fir_design="firwin",n_jobs=1,verbose="ERROR")
        raw.resample(FS,n_jobs=1,verbose="ERROR")
        c=ledger[ledger.condition==cond].sort_values("start_s")
        grid_start=int(round(c.start_s.iloc[0]*FS))
        grid_end=int(round((c.start_s.iloc[-1]+5)*FS))
        data=raw.get_data(start=grid_start,stop=grid_end)
        del raw
        use=np.array([n not in removed for n in names])
        active_names=[n for n in names if n not in removed]
        eeg=recorded_average_reference(data[:len(names)],use)[use]
        eye=data[len(names):]
        train=np.flatnonzero(c.training.to_numpy(bool))
        model=fit_eog_regression(grab(eeg,train),grab(eye,train))
        start=round(window[f"{cond}_start_s"]*FS)-grid_start
        ix=np.arange(start//N,start//N+duration//5)
        y=model.apply(eeg[:,start:start+duration*FS],eye[:,start:start+duration*FS])
        e=eye[:,start:start+duration*FS]
        expected=c.iloc[ix].residual_max_ptp_uv.to_numpy(float)
        actual=np.ptp(y.reshape(len(active_names),duration//5,N),axis=2).max(axis=0)*1e6
        np.testing.assert_allclose(actual,expected,rtol=1e-8,atol=1e-7)
        fig,axs=plt.subplots(duration//5,1,figsize=(11,2.25*(duration//5)),sharex=True)
        for j,ax in enumerate(np.atleast_1d(axs)):
            seg=y[:,j*N:(j+1)*N]*1e6
            non=[i for i,name in enumerate(active_names) if name not in CHANNELS]
            extra=max(non,key=lambda i:np.ptp(seg[i]))
            ixs=[active_names.index(ch) for ch in CHANNELS]+[extra]
            t=np.arange(N)/FS
            for k,i in enumerate(ixs):ax.plot(t,seg[i]+k*100,lw=.6)
            for k in range(2):ax.plot(t,e[k,j*N:(j+1)*N]*1e6/3+(6+k)*100,lw=.5,color="#a83e33")
            ax.set_yticks(np.arange(8)*100,[*[active_names[i] for i in ixs],"VEOG/3","HEOG/3"],fontsize=7)
            ax.set_title(f"{window[f'{cond}_start_s']+j*5:g} s | max active scalp p2p {actual[j]:.1f} µV",fontsize=9)
            ax.grid(alpha=.15)
        axs[-1].set_xlabel("Seconds within epoch; EEG offsets 100 µV; EOG display divided by 3")
        fig.suptitle(f"{subject} {cond} | {reference} | {policy} | local-only review")
        fig.tight_layout()
        fig.savefig(out/f"{cond}.png",dpi=115)
        plt.close(fig)
        print(f"{subject} {cond}: all selected epoch max p2p values match saved QC ledger",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--run-root",type=Path,required=True)
    p.add_argument("--baseline",type=Path,default=Path("results/cohort_qc"))
    p.add_argument("--reference-review",type=Path,default=Path("results/electrode_review"))
    p.add_argument("--subject",required=True)
    p.add_argument("--reference",required=True,choices=["frozen_previous","extra_reference_sensitivity"])
    p.add_argument("--policy",required=True,choices=["center","expanded","buffer_outside_awake"])
    p.add_argument("--duration",type=int,choices=[20,30,60],required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    plot_candidate(a.data_root,a.run_root,a.baseline,a.reference_review,a.subject,a.reference,a.policy,a.duration,a.out)
