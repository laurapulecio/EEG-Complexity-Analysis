"""Create auditable rejection and review-hold masks, plus optional pilot-only excerpts."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.artifact_qc import common_interval
from eegstudy.config import CHANNELS,CONDITIONS
from reference_review import write_csv

def run(pilot_root,review_root,out,export_screen_only=False,annotations=None):
    if out.exists():raise ValueError("Use a fresh output directory")
    out.mkdir(parents=True)
    manual={}
    if annotations is not None:
        table=pd.read_csv(annotations,dtype={"subject":str},keep_default_na=False)
        for row in table.itertuples(index=False):
            key=(row.subject,row.condition,int(row.epoch))
            if key in manual or row.condition not in CONDITIONS or not 0<=key[2]<12 or row.decision not in {"reject_probable","hold_review"} or not row.reason:
                raise ValueError(f"Invalid/duplicate annotation {key}")
            manual[key]=(row.decision,row.reason)
    used=set()
    manifest=[];decisions=[]
    for sub in sorted(review_root.glob("sub-*")):
        pilot=pilot_root/sub.name
        meta=json.loads((pilot/"run.json").read_text());subject=meta["subject"]
        rows=pd.read_csv(sub/"epoch_review.csv",keep_default_na=False)
        masks={k:[] for k in ("scalp150_screen_only","scalp150_review_guarded")}
        for c in CONDITIONS:
            a=rows[rows.condition==c].sort_values("epoch")
            if len(a)!=12:raise ValueError(f"Expected twelve epochs for {subject} {c}")
            technical=a.technical_ok.to_numpy(dtype=bool)
            amplitude=(a.max_scalp_ptp_uv<=150).to_numpy()
            ocular=a.ocular_advisory.to_numpy(dtype=bool)
            hf=(a.hf_advisory_channels!="").to_numpy()
            jump=(a.jump_advisory_channels!="").to_numpy()
            manual_labels=[]
            for i in range(12):
                key=(subject,c,i)
                if key in manual:used.add(key)
                manual_labels.append(manual.get(key,("","")))
            reject=np.array([a[0]=="reject_probable" for a in manual_labels])
            hold=np.array([a[0]=="hold_review" for a in manual_labels])
            screen=technical&amplitude&~reject
            guard=screen & ~(ocular|hf|jump|hold)
            masks["scalp150_screen_only"].append(screen)
            masks["scalp150_review_guarded"].append(guard)
            for i in range(12):
                reasons=[]
                if not technical[i]:reasons.append("technical failure/padding or compromised EOG fit")
                if not amplitude[i]:reasons.append("active scalp p2p >150 uV")
                if ocular[i]:reasons.append("residual ocular advisory")
                if hf[i]:reasons.append("high frequency advisory")
                if jump[i]:reasons.append("raw jump advisory")
                if manual_labels[i][0]:reasons.append(manual_labels[i][0]+": "+manual_labels[i][1])
                label="excluded_by_screen" if not screen[i] else "hold_for_review" if not guard[i] else "screen_pass_not_certified_clean"
                decisions.append(dict(subject=subject,condition=c,epoch=i,start_s=meta["segment_starts_s"][c]+i*5,
                    stop_s=meta["segment_starts_s"][c]+(i+1)*5,decision=label,manual_decision=manual_labels[i][0],reasons="; ".join(reasons)))
        # Neither policy uses complexity, condition-level inference, or unequal lengths.
        for policy,by_condition in masks.items():
            interval=common_interval(by_condition,6)
            label="no_matched_30s" if interval is None else "candidate_only"
            for c in CONDITIONS:
                manifest.append(dict(subject=subject,condition=c,policy=policy,status=label,
                    relative_start_s=(5*interval[0] if interval else None),
                    absolute_start_s=(meta["segment_starts_s"][c]+5*interval[0] if interval else None),
                    duration_s=30 if interval else None))
            if interval and (policy.endswith("review_guarded") or export_screen_only):
                with np.load(pilot/"full_scalp_segments.npz",allow_pickle=False) as f:
                    names=list(map(str,f["channels"]));target=[names.index(n) for n in CHANNELS]
                    l,r=[k*5*250 for k in interval]
                    np.savez_compressed(out/f"sub-{subject}_{policy}_candidate.npz",channels=np.array(CHANNELS),
                        **{c:f[f"recorded_average_eog_{c}"][target,l:r] for c in CONDITIONS})
    if set(manual)!=used:raise ValueError("Some annotations do not match input subject/condition/epoch")
    write_csv(out/"epoch_decisions.csv",decisions);write_csv(out/"window_manifest.csv",manifest)
    (out/"run.json").write_text(json.dumps(dict(status="exploratory selection, not certified clean",
        duration_s=30,selection="same relative start in all conditions, closest center with earlier tie",
        screen_only_export=export_screen_only,annotations=str(annotations) if annotations else None,
        caution="review_guarded treats advisories as holds, not confirmed artifacts; no automatic fallback to shorter windows"),indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot-root",required=True,type=Path);p.add_argument("--review-root",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path);p.add_argument("--annotations",type=Path,help="Optional pilot manual annotations CSV (reject/hold only)");p.add_argument("--export-screen-only",action="store_true",help="Export explicitly exploratory candidates even with unresolved advisories")
    a=p.parse_args();run(a.pilot_root,a.review_root,a.out,a.export_screen_only,a.annotations)
