"""Residual artifact screen using raw EEG/EOG and precomputed pilot residuals.

Fixed rule only; amplitude and accessory evidence remain distinct from confirmed artifacts.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import mne
from scipy.signal import welch
from scipy.integrate import trapezoid
from eegstudy.artifact_qc import raw_technical_screen,positive_robust_z,pad_rejections,common_interval
from eegstudy.config import CHANNELS,CONDITIONS
from eegstudy.io import find_recording,validate_triplet
from eegstudy.reference import auxiliary_types,contiguous_epochs,longest_clean_run,recorded_average_reference
from reference_review import write_csv

EPOCH_S=5
FS=250.
LIMITS=(100,150,200)
DURATIONS=(30,60)

def get_eog(raw,start_s,n_times):
    r=raw.copy().pick(["VEOG","HEOG"]).reorder_channels(["VEOG","HEOG"]).load_data(verbose="ERROR")
    r.filter(.1,30.,picks=["VEOG","HEOG"],method="fir",fir_design="firwin",n_jobs=1,verbose="ERROR").resample(FS,n_jobs=1,verbose="ERROR")
    start=round(start_s*FS)
    return r.get_data(start=start,stop=start+n_times)

def band_rms(x,fs):
    """Raw rereferenced scalp 70–100 Hz power, excluding 50/60 Hz mains fundamentals.

    This is a muscle/noise advisory, not a classifier; high-frequency brain activity
    and broadband recording noise can also contribute.
    """
    f,p=welch(x,fs=fs,nperseg=round(fs),axis=1,detrend="constant")
    low=(f>=1)&(f<=30);high=(f>=70)&(f<=100)
    lp=trapezoid(p[:,low],f[low],axis=1)
    hp=trapezoid(p[:,high],f[high],axis=1)
    return np.sqrt(np.maximum(hp,0))*1e6,np.divide(hp,lp,out=np.zeros_like(hp),where=lp>0)

def plot_epochs(path,x,eog,names,rows,active,target):
    """Fixed scale five target traces, maximum-amplitude active non-target trace, EOG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(3,4,figsize=(16,10),sharex=True)
    x=x*1e6;eog=eog*1e6;t=np.arange(x.shape[2])/FS
    for j,ax in enumerate(axs.flat):
        r=rows[j]
        pool=[i for i in active if i not in target]
        extra=max(pool,key=lambda i:np.ptp(x[j,i])) if pool else target[0]
        for k,i in enumerate(target+[extra]):
            ax.plot(t,x[j,i]+k*100,lw=.5,color=["#2474a7","#16856c","#d48a22","#a33d72","#7558a6","#777777"][k])
        # EOG traces separately compressed by fixed factor; label that explicitly.
        for k in range(2):ax.plot(t,eog[j,k]/3+(6+k)*100,lw=.5,color="#ba3c38")
        ax.set_yticks(np.arange(8)*100,[*CHANNELS,names[extra],"VEOG/3","HEOG/3"],fontsize=7)
        ax.set_ylim(-220,900);ax.set_xlim(0,EPOCH_S)
        note=[]
        if not r["technical_ok"]:note.append("technical")
        if r["max_scalp_ptp_uv"]>150:note.append(">150 µV")
        if r["ocular_advisory"]:note.append("ocular")
        if r["hf_advisory_channels"]:note.append("HF")
        if r["jump_advisory_channels"]:note.append("jump")
        ax.set_title(f"{j*5:02d}–{(j+1)*5:02d}s  "+(", ".join(note) if note else "no screen flag"),fontsize=8)
    fig.suptitle("Residual EEG and EOG by 5 s epoch | 100 µV offsets; EOG display ÷3 | fixed scale may clip excursions")
    fig.tight_layout();fig.savefig(path,dpi=130);plt.close(fig)

def review_subject(data_root,pilot,out):
    meta=json.loads((pilot/"run.json").read_text())
    sub=meta["subject"];out=Path(out)
    if out.exists():raise ValueError("Use fresh output directory")
    if meta["status"].startswith("blocked"):raise ValueError(f"Blocked prior pilot {sub}")
    out.mkdir(parents=True)
    masks={}; channel_rows=[]; epoch_rows=[]
    with np.load(pilot/"full_scalp_segments.npz",allow_pickle=False) as cache:
        names=list(map(str,cache["channels"]))
        include=np.array([n not in meta["reference_excluded"] for n in names])
        active=np.flatnonzero(include).tolist();target=[names.index(n) for n in CHANNELS]
        for c in CONDITIONS:
            header=find_recording(data_root,sub,c);validate_triplet(header)
            raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
            aux=auxiliary_types(raw.ch_names);raw.set_channel_types(aux,verbose="ERROR")
            sf=raw.info["sfreq"];start_s=meta["segment_starts_s"][c]
            clean=cache[f"recorded_average_eog_{c}"]
            epochs=contiguous_epochs(clean,FS,EPOCH_S)
            eog_epochs=contiguous_epochs(get_eog(raw,start_s,clean.shape[1]),FS,EPOCH_S)
            bounds=round(start_s*sf);n=round(EPOCH_S*sf)
            raw_names=names+["VEOG","HEOG"]+(["EMG"] if "EMG" in aux else [])
            screens=[];hf=[];ratios=[];emg=[]
            for ep in range(len(epochs)):
                data=raw.get_data(picks=raw_names,start=bounds+ep*n,stop=bounds+(ep+1)*n)
                if data.shape[1]!=n:raise ValueError("Short raw epoch")
                q=raw_technical_screen(data,sf);screens.append(q)
                reref=recorded_average_reference(data[:len(names)],include)
                b,r=band_rms(reref,sf);hf.append(b);ratios.append(r)
                if "EMG" in aux:
                    b_emg,_=band_rms(data[-1:],sf);emg.append(float(b_emg[0]))
                else:emg.append(None)
            hf=np.array(hf);ratios=np.array(ratios)
            hz=positive_robust_z(hf);rz=positive_robust_z(ratios)
            p2p=np.ptp(epochs,axis=2)*1e6
            # A technically suspect EOG regressor compromises the original full-condition fit.
            eog_bad=np.array([q["technical_flag"][len(names):len(names)+2].any() for q in screens])
            scalp_bad=np.array([q["technical_flag"][active].any() for q in screens])
            technical_ok=~pad_rejections(scalp_bad,neighbors=1)
            if eog_bad.any():technical_ok[:]=False
            local=[]
            for ep,q in enumerate(screens):
                eog_ptp=np.ptp(eog_epochs[ep],axis=1)*1e6
                corr=np.corrcoef(np.vstack([epochs[ep,target],eog_epochs[ep]]))[:len(target),len(target):]
                corrmax=np.nanmax(np.abs(corr),axis=0)
                ocular=bool(np.any((eog_ptp>100)&(corrmax>.5)))
                # Require both unusually high absolute HF and high HF/low-frequency ratio.
                hf_flags=[names[i] for i in active if hz[ep,i]>5 and rz[ep,i]>5]
                jumps=[raw_names[i] for i in active+[len(names),len(names)+1] if q["jump_advisory"][i]]
                r=dict(subject=sub,condition=c,epoch=ep,start_relative_s=ep*5,end_relative_s=(ep+1)*5,
                    technical_ok=bool(technical_ok[ep]),scalp_technical_channels=";".join(names[i] for i in active if q["technical_flag"][i]),
                    eog_fit_compromised=bool(eog_bad.any()),eog_technical_channels=";".join(raw_names[i] for i in [len(names),len(names)+1] if q["technical_flag"][i]),
                    max_target_ptp_uv=float(p2p[ep,target].max()),max_scalp_ptp_uv=float(p2p[ep,active].max()),
                    scalp_over150_channels=";".join(names[i] for i in active if p2p[ep,i]>150),
                    veog_ptp_uv=float(eog_ptp[0]),heog_ptp_uv=float(eog_ptp[1]),veog_max_abs_r=float(corrmax[0]),heog_max_abs_r=float(corrmax[1]),
                    ocular_advisory=ocular,hf_advisory_channels=";".join(hf_flags),jump_advisory_channels=";".join(jumps),
                    emg_hf_rms_uv=emg[ep])
                local.append(r)
                for i,ch in enumerate(raw_names):
                    is_scalp=i<len(names)
                    channel_rows.append(dict(subject=sub,condition=c,epoch=ep,channel=ch,
                        active_reference=(bool(include[i]) if is_scalp else False),is_target=ch in CHANNELS,
                        **{k:v[i].item() for k,v in q.items()},residual_ptp_uv=float(p2p[ep,i]) if is_scalp else None,
                        raw_referenced_hf_rms_uv=float(hf[ep,i]) if is_scalp else None,
                        hf_low_ratio=float(ratios[ep,i]) if is_scalp else None,
                        hf_robust_z=float(hz[ep,i]) if is_scalp else None,ratio_robust_z=float(rz[ep,i]) if is_scalp else None))
            epoch_rows.extend(local)
            masks[c]={"technical":technical_ok}
            for limit in LIMITS:
                masks[c][f"target_{limit}"]=technical_ok & (p2p[:,target]<=limit).all(axis=1)
                masks[c][f"scalp_{limit}"]=technical_ok & (p2p[:,active]<=limit).all(axis=1)
            plot_epochs(out/f"{c}_epochs.png",epochs,eog_epochs,names,local,active,target)
            print(f"{sub} {c}: raw technical {int(scalp_bad.sum())}/12, EOG compromised={bool(eog_bad.any())}, "
                  f"scalp150={masks[c]['scalp_150'].sum()}/12; ocular={sum(r['ocular_advisory'] for r in local)}, HF={sum(bool(r['hf_advisory_channels']) for r in local)}",flush=True)
    write_csv(out/"epoch_review.csv",epoch_rows);write_csv(out/"channel_epochs.csv",channel_rows)
    mask_rows=[];window_rows=[]
    for policy in masks[next(iter(CONDITIONS))]:
        for c in CONDITIONS:
            m=masks[c][policy]
            mask_rows.append(dict(subject=sub,condition=c,policy=policy,mask="".join("1" if x else "0" for x in m),
                accepted_epochs=int(m.sum()),n_epochs=len(m),longest_contiguous_s=5*longest_clean_run(m)))
        joint=[masks[c][policy] for c in CONDITIONS]
        for duration in DURATIONS:
            a=common_interval(joint,duration//5)
            window_rows.append(dict(subject=sub,policy=policy,duration_s=duration,available=a is not None,
                start_relative_s=5*a[0] if a else None,end_relative_s=5*a[1] if a else None))
    write_csv(out/"masks.csv",mask_rows);write_csv(out/"matched_windows.csv",window_rows)
    (out/"run.json").write_text(json.dumps(dict(subject=sub,source_pilot=str(pilot),epoch_seconds=5,
        scalp_excluded=meta["reference_excluded"],raw_technical="p2p < 1 µV or exact plateau >=0.2s; active scalp flags padded one epoch; any EOG flag blocks condition fit",
        jump_advisory="raw adjacent step >100 µV",ocular_advisory="filtered EOG p2p >100 µV and target max abs r >.5",
        hf_advisory="raw rereferenced 70–100 Hz RMS and high/1–30 Hz power ratio both robust log z>5 within recording",
        limits_uv=LIMITS,primary_candidate="scalp_150, matched 30 s, closest center, earlier tie",
        status="selection feasibility only; amplitude/muscle/ocular screens not validated artifacts; no features computed"),indent=2))
    print(f"{sub}: finished",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True);p.add_argument("--pilot-root",type=Path,required=True)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    for subject in a.subjects:review_subject(a.data_root,a.pilot_root/f"sub-{subject}",a.out/f"sub-{subject}")
