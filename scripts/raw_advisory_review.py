"""Targeted visual review of raw jump/high-frequency advisories, not auto-rejection."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import mne
from scipy.signal import butter,sosfiltfilt
from eegstudy.io import find_recording,validate_triplet
from eegstudy.reference import recorded_average_reference,auxiliary_types
from reference_review import write_csv

def run(data_root,pilot_root,review_root,out):
    if out.exists():raise ValueError("Use fresh output")
    out.mkdir(parents=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    stats=[]
    for sub in sorted(review_root.glob("sub-*")):
        pilot=pilot_root/sub.name;meta=json.loads((pilot/"run.json").read_text())
        subject=meta["subject"]
        with np.load(pilot/"full_scalp_segments.npz",allow_pickle=False) as f:names=list(map(str,f["channels"]))
        include=np.array([n not in meta["reference_excluded"] for n in names])
        a=pd.read_csv(sub/"epoch_review.csv",keep_default_na=False)
        for _,row in a.iterrows():
            if not row.hf_advisory_channels and not row.jump_advisory_channels:continue
            c=row.condition;ep=int(row.epoch)
            header=find_recording(data_root,subject,c);validate_triplet(header)
            raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
            aux=auxiliary_types(raw.ch_names);fs=raw.info["sfreq"]
            start=round((meta["segment_starts_s"][c]+ep*5)*fs);n=round(5*fs)
            if row.jump_advisory_channels:
                chs=row.jump_advisory_channels.split(";");y=raw.get_data(picks=chs,start=start,stop=start+n)*1e6
                fig,axs=plt.subplots(len(chs),1,figsize=(8,2.6*len(chs)),squeeze=False)
                for i,ch in enumerate(chs):
                    k=int(np.argmax(np.abs(np.diff(y[i])))+1);d=float(y[i,k]-y[i,k-1])
                    l=max(0,k-round(.04*fs));r=min(n,k+round(.04*fs))
                    axs[i,0].plot((np.arange(l,r)-k)/fs*1000,y[i,l:r]-y[i,l],lw=.8);axs[i,0].axvline(0,color="#b43c38",ls="--")
                    axs[i,0].set(title=f"{ch}: {d:.1f} µV step",ylabel="Relative µV",xlabel="ms relative to jump")
                    stats.append(dict(subject=subject,condition=c,epoch=ep,channel=ch,advisory="jump",
                        time_relative_to_epoch_s=k/fs,value=d,units="uV signed adjacent-sample jump"))
                fig.tight_layout();fig.savefig(out/f"{subject}_{c}_{ep}_jump.png",dpi=130);plt.close(fig)
            if row.hf_advisory_channels:
                chs=row.hf_advisory_channels.split(";");picks=names+(["EMG"] if "EMG" in aux else [])
                # Add one second context before/after where the original file allows it.
                l=max(0,start-round(fs));r=min(raw.n_times,start+n+round(fs))
                parent=raw.get_data(picks=picks,start=l,stop=r)
                eeg=recorded_average_reference(parent[:len(names)],include)
                wanted=[names.index(ch) for ch in chs]
                x=eeg[wanted]
                if "EMG" in aux:x=np.vstack([x,parent[-1]]);chs=chs+["EMG (raw)"]
                filt=sosfiltfilt(butter(4,[70,100],btype="bandpass",fs=fs,output="sos"),x,axis=1)[:,start-l:start-l+n]*1e6
                fig,ax=plt.subplots(figsize=(10,max(4,.3*len(chs)+1)))
                t=np.arange(n)/fs
                offset=35
                for k,ch in enumerate(chs):
                    ax.plot(t,filt[k]+k*offset,lw=.4)
                    stats.append(dict(subject=subject,condition=c,epoch=ep,channel=ch,advisory="hf",
                        time_relative_to_epoch_s=None,value=float(np.sqrt(np.mean(filt[k]**2))),units="uV 70–100 Hz time-domain RMS"))
                ax.set_yticks(np.arange(len(chs))*offset,chs,fontsize=8)
                ax.set(title=f"{subject} {c} {ep*5}–{(ep+1)*5}s: high-frequency advisory, 35 µV offsets",xlabel="Seconds")
                fig.tight_layout();fig.savefig(out/f"{subject}_{c}_{ep}_hf.png",dpi=140);plt.close(fig)
    if stats:write_csv(out/"advisory_summary.csv",stats)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--data-root",required=True,type=Path);p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--review-root",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();run(a.data_root,a.pilot_root,a.review_root,a.out)
