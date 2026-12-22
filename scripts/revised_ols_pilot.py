"""Refit ocular regression after authorized provisional artifact/channel exclusions.

Use the same safe training masks, balanced epoch count, reference and guard as ICA.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.config import CHANNELS,CONDITIONS
from eegstudy.reference import recorded_average_reference,contiguous_epochs
from eegstudy.artifacts import fit_eog_regression
from eegstudy.artifact_qc import common_interval
from eegstudy.ica_qc import balanced_epoch_indices
from ica_pilot import FS,N,EXTRA_EXCLUSIONS,get_epoch_mask,grab,ocular_flags,RULES
from reference_review import write_csv

def run(subject,pre,pilot_root,review_root,annotation_path,out):
    if out.exists():raise ValueError("Use fresh output")
    out.mkdir(parents=True)
    meta=json.loads((pilot_root/f"sub-{subject}"/"run.json").read_text())
    removed=sorted(set(meta["reference_excluded"])|set(EXTRA_EXCLUSIONS.get(subject,[])))
    table=pd.read_csv(annotation_path,dtype={"subject":str},keep_default_na=False)
    manual={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in table.itertuples()}
    old=pd.read_csv(review_root/f"sub-{subject}"/"epoch_review.csv",keep_default_na=False)
    masks={c:get_epoch_mask(old,subject,c,manual,removed) for c in CONDITIONS}
    train=balanced_epoch_indices(list(masks.values()),np.arange(12))
    candidate={};decisions=[];windows=[]
    with np.load(pre/f"sub-{subject}"/"pre_ica.npz",allow_pickle=False) as f:
        all_names=list(map(str,f["channels"]));active=np.array([ch not in removed for ch in all_names])
        names=[n for n in all_names if n not in removed]
        if not set(CHANNELS)<=set(names):raise ValueError("Excluded study target")
        target=[names.index(n) for n in CHANNELS]
        for i,c in enumerate(CONDITIONS):
            x=recorded_average_reference(f[f"eeg_{c}"],active)[active]
            e=f[f"eog_{c}"]
            y=fit_eog_regression(grab(x,train[i]),grab(e,train[i])).apply(x,e)
            candidate[c]=y
            ocular,cor=ocular_flags(y,e,target);orig,orig_cor=ocular_flags(x,e,target)
            ptp=np.ptp(contiguous_epochs(y,FS,5),axis=2)*1e6
            amp=masks[c] & (ptp<=150).all(axis=1)
            guard=amp&~ocular
            for j in range(12):
                decisions.append(dict(subject=subject,condition=c,epoch=j,base_ok=bool(masks[c][j]),
                    max_scalp_ptp_uv=float(ptp[j].max()),ocular_advisory_before=bool(orig[j]),ocular_advisory_after=bool(ocular[j]),
                    median_eog_r_before=float(orig_cor[j]),median_eog_r_after=float(cor[j]),
                    amplitude_screen_ok=bool(amp[j]),guarded_ok=bool(guard[j])))
        for policy in ("amplitude_screen_ok","guarded_ok"):
            masks2=[[r[policy] for r in decisions if r["condition"]==c] for c in CONDITIONS]
            for duration in RULES["matched_durations_s"]:
                interval=common_interval(masks2,duration//5)
                windows.append(dict(subject=subject,policy=policy,duration_s=duration,available=interval is not None,
                    start_relative_s=interval[0]*5 if interval else None,end_relative_s=interval[1]*5 if interval else None))
                if interval is not None and policy=="guarded_ok":
                    l,h=[i*N for i in interval]
                    np.savez_compressed(out/f"guarded_candidate_{duration}s.npz",channels=np.array(CHANNELS),
                        **{c:candidate[c][target,l:h] for c in CONDITIONS})
    write_csv(out/"epoch_decisions.csv",decisions);write_csv(out/"matched_windows.csv",windows)
    (out/"run.json").write_text(json.dumps(dict(subject=subject,excluded_scalp=removed,train_epochs_per_condition=[a.tolist() for a in train],
        status="exploratory revised regression, no final clean-data certification"),indent=2))
    print(f"{subject}: revised OLS prepared",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--pre-root",required=True,type=Path);p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--review-root",required=True,type=Path);p.add_argument("--annotations",required=True,type=Path)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    for subject in a.subjects:run(subject,a.pre_root,a.pilot_root,a.review_root,a.annotations,a.out/f"sub-{subject}")
