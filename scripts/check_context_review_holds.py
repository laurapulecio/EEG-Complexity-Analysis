"""Recompute native neighbor evidence for the explicit visual review holds."""
import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd

from eegstudy.reference import auxiliary_types, recorded_average_reference
from eegstudy.io import find_recording, validate_triplet
from eegstudy.artifact_qc import raw_technical_screen
from eegstudy.electrode_evidence import nearest_active, local_amplitude
from awake_context_sensitivity import reference_config


def check(root, holds, baseline, review, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    a=pd.read_csv(holds,dtype={"subject":str})
    b=pd.read_csv(baseline/"subject_availability.csv",dtype={"subject":str},keep_default_na=False)
    r=pd.read_csv(review/"candidate_summary.csv",dtype={"subject":str},keep_default_na=False)
    coords=mne.channels.make_standard_montage("standard_1005").get_positions()["ch_pos"]
    fig,axs=plt.subplots(len(a),1,figsize=(11,2.5*len(a)),sharex=True)
    for ax,h in zip(np.atleast_1d(axs),a.itertuples()):
        path=find_recording(root,h.subject,h.condition);validate_triplet(path)
        raw=mne.io.read_raw_brainvision(str(path),preload=False,verbose="ERROR")
        raw.set_channel_types(auxiliary_types(raw.ch_names),verbose="ERROR")
        fs=raw.info["sfreq"]
        names=[c for c,t in zip(raw.ch_names,raw.get_channel_types()) if t=="eeg"]
        _,removed=reference_config(h.subject,b,r)[h.reference]
        inc=np.array([n not in removed for n in names])
        near=nearest_active(np.array([coords[n] for n in names]),inc)
        i=names.index(h.channel);nb=near[i]
        x=raw.get_data(picks=names,start=round(h.start_s*fs),stop=round((h.start_s+5)*fs))
        q=raw_technical_screen(x,fs)
        reref=recorded_average_reference(x,inc)
        info=local_amplitude(reref,i,nb)
        actual=[info["ptp_uv"],info["ratio"],info["median_abs_r"],q["max_step_uv"][i]]
        expected=[h.native_car_ptp_uv,h.neighbor_ptp_ratio,h.median_abs_neighbor_r,h.max_native_step_uv]
        np.testing.assert_array_less(np.abs(np.array(actual)-expected),[.051,.0051,.0051,.051])
        print(h.subject,h.condition,h.start_s,h.channel,"native summary matches rounded review evidence",flush=True)
        t=np.arange(x.shape[1])[::10]/fs
        for idx in [i]+nb:
            y=(reref[idx]-np.median(reref[idx]))*1e6
            ax.plot(t,y[::10],lw=.65,label=names[idx])
        ax.legend(loc="upper right",fontsize=7,ncol=5);ax.grid(alpha=.2)
        ax.set_title(f"{h.subject} {h.condition} {h.start_s}–{h.start_s+5}s | {h.channel} and four neighbors")
        ax.set_ylabel("µV")
    axs[-1].set_xlabel("Seconds within epoch | native CAR, median-centered display")
    fig.tight_layout()
    if out.exists():raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out,dpi=100)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--holds",type=Path,default=Path("docs/AWAKE_CONTEXT_REVIEW_HOLDS.csv"))
    p.add_argument("--baseline",type=Path,default=Path("results/cohort_qc"))
    p.add_argument("--reference-review",type=Path,default=Path("results/electrode_review"))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    check(a.data_root,a.holds,a.baseline,a.reference_review,a.out)
