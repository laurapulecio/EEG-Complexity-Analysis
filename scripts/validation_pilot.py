"""Cross-participant pilot of fixed reference/ocular/QC rules; no final cohort inference."""
import argparse
import json
from pathlib import Path
import numpy as np
from eegstudy.config import CHANNELS, CONDITIONS, SUBJECTS
from eegstudy.io import find_recording
from eegstudy.validation import channel_screen, fixed_window_qc, contiguous_window_summary
from eegstudy.reference import recorded_average_reference
from eegstudy.artifacts import fit_eog_regression, blocked_holdout
from eegstudy.metrics import pooled_histogram_edges, shannon_entropy, log_scales, hurst_rs, dfa
from reference_review import full_segment, FS, write_csv, diagnostic_rows, plot_trace_check

VARIANTS=("filter_only","recorded_average","recorded_average_eog")
BINS=(50,100,200)
THRESHOLDS=(100,150,200)
WINDOWS=(("full60",0,60),("first30",0,30),("last30",30,60))

def subject_review(root,subject,out):
    names=None; raw={}; eogs={}; starts={}; qc=[]; auxiliaries={}
    for c in CONDITIONS:
        n,x,eog,start,aux=full_segment(find_recording(root,subject,c),return_aux=True)
        auxiliaries[c]=aux
        if names is not None and names!=n: raise ValueError("Channel montage mismatch")
        names=n; raw[c]=x; eogs[c]=eog; starts[c]=start
        screen=channel_screen(x)
        print(f"{subject} {c}: loaded {len(n)} scalp channels, start {start:g}s",flush=True)
        for i,ch in enumerate(n):
            qc.append(dict(subject=subject,condition=c,channel=ch,**{k:a[i].item() for k,a in screen.items()}))
    flags=sorted({r["channel"] for r in qc if r["technical_flag"]})
    advisory=sorted({r["channel"] for r in qc if r["advisory_flag"]})
    include=np.array([n not in flags for n in names])
    target=[names.index(ch) for ch in CHANNELS]
    out.mkdir(parents=True,exist_ok=False)
    write_csv(out/"channel_qc.csv",qc)
    meta=dict(subject=subject,reference_excluded=flags,rms_advisory=advisory,
        technical_rule="filtered p2p < 1 uV OR (SD < 1 uV AND SD / montage median < .05)",
        reference="mean of recorded scalp channels, same technical exclusions across conditions",
        analysis_targets=list(CHANNELS),auxiliaries_by_condition=auxiliaries,segment_starts_s=starts,segment_duration_s=60,
        sampling_hz=FS,filter_hz=[.1,30],stage="exploratory; neither automatic rejection nor cohort inference")
    if set(flags)&set(CHANNELS):
        meta["status"]="blocked: technically flagged analysis target"
        (out/"run.json").write_text(json.dumps(meta,indent=2))
        print(f"{subject}: blocked target QC: {flags}",flush=True)
        return
    signals={v:{} for v in VARIANTS}; full={v:{} for v in VARIANTS}
    held=[]; diagnostics=[]; thresholds=[]
    for c in CONDITIONS:
        x,eog=raw[c],eogs[c]
        avg=recorded_average_reference(x,include)
        cleaned=fit_eog_regression(avg,eog).apply(avg,eog)
        for h in blocked_holdout(avg[target],eog):
            held.append(dict(subject=subject,condition=c,**h))
        for v,y in zip(VARIANTS,(x,avg,cleaned)):
            full[v][c]=y; signals[v][c]=y[target]
            diagnostics.append(dict(subject=subject,**diagnostic_rows(c,v,y[target],eog)))
            for limit in THRESHOLDS:
                t,s=fixed_window_qc(y,FS,target,include,limit)
                thresholds.append(dict(subject=subject,condition=c,variant=v,threshold_uv=limit,
                    target_mask="".join("1" if z else "0" for z in t),
                    scalp_mask="".join("1" if z else "0" for z in s),
                    **{"target_"+k:v for k,v in contiguous_window_summary(t).items()},
                    **{"scalp_"+k:v for k,v in contiguous_window_summary(s).items()}))
    # Equal contiguous feature windows, common boundaries and identical scaling ranges
    # across the two halves and the minute. No adaptive selection, no stitching.
    metrics=[]
    for i,ch in enumerate(CHANNELS):
        arrays={(v,c):signals[v][c][i] for v in VARIANTS for c in CONDITIONS}
        # Standardized using each 60 s segment's own mean/SD; halves use same full-segment transform.
        std={k:(a-a.mean())/a.std() for k,a in arrays.items()}
        for bins in BINS:
            edges=pooled_histogram_edges(list(arrays.values()),bins=bins)
            z_edges=pooled_histogram_edges(list(std.values()),bins=bins)
            for (v,c),a in arrays.items():
                for label,l,r in WINDOWS:
                    start,stop=round(l*FS),round(r*FS)
                    y=a[start:stop]; z=std[(v,c)][start:stop]
                    metrics.append(dict(subject=subject,condition=c,channel=ch,variant=v,window=label,bins=bins,
                         amplitude_entropy_bits=shannon_entropy(y,edges),standardized_entropy_bits=shannon_entropy(z,z_edges)))
    scaling=[]
    for v,by in signals.items():
        for c,x in by.items():
            for i,ch in enumerate(CHANNELS):
                for label,l,r in WINDOWS:
                    y=x[i,round(l*FS):round(r*FS)]
                    scales=log_scales(len(y),minimum=round(.25*FS),maximum=round(5*FS),count=16)
                    rs,df=hurst_rs(y,scales),dfa(y,scales)
                    scaling.append(dict(subject=subject,condition=c,channel=ch,variant=v,window=label,
                        rs_slope=rs.exponent,rs_r2=rs.r_squared,dfa_slope=df.exponent,dfa_r2=df.r_squared))
    for name,rows in (("heldout",held),("diagnostics",diagnostics),("thresholds",thresholds),
                      ("entropy_sensitivity",metrics),("scaling_sensitivity",scaling)):
        write_csv(out/(name+".csv"),rows)
    plot_trace_check(out,signals)
    np.savez_compressed(out/"full_scalp_segments.npz",channels=np.array(names),
       **{f"recorded_average_eog_{c}":full["recorded_average_eog"][c] for c in CONDITIONS})
    meta["status"]="complete: fixed candidate sensitivity only"
    meta["entropy_bins"]=list(BINS);meta["scaling_window_s"]=[.25,5];meta["thresholds_uv"]=list(THRESHOLDS)
    (out/"run.json").write_text(json.dumps(meta,indent=2))
    print(f"{subject}: completed; technical exclusion={flags}; advisory={advisory}",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",required=True,type=Path);p.add_argument("--subjects",nargs="+",required=True,choices=SUBJECTS)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    for subject in a.subjects:
        subject_review(a.data_root,subject,a.out/f"sub-{subject}")
if __name__=="__main__": main()
