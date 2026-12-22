"""Quality-only extension to the seven participants outside the method pilot.

Stage screen verifies all nine pinned files per subject, reads the three
recordings once for the exact 60-s FIR/downsampled pilot segments, and runs
the original technical/reference/EOG and raw-epoch screens. Stage compare
uses the frozen balanced ocular regression/ICA rules, never entropy,
spectra or scaling. These are conditional automatic feasibility results,
not certification of artifact-free data or a final cohort protocol.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.config import SUBJECTS, CHANNELS, CONDITIONS
from eegstudy.io import find_recording
from eegstudy.validation import channel_screen, fixed_window_qc, contiguous_window_summary
from eegstudy.reference import recorded_average_reference
from eegstudy.artifacts import fit_eog_regression, blocked_holdout, median_abs_eog_correlation
from eegstudy.ica_qc import balanced_epoch_indices
from acquire_data import read_manifest, verify
from reference_review import full_segment, write_csv, diagnostic_rows, FS
from residual_artifact_review import review_subject
from ica_pilot import get_epoch_mask, grab, EXTRA_EXCLUSIONS, run_subject as run_ica
from revised_ols_pilot import run as run_ols

PILOT=("1010","1033","1046")
EXTENSION=tuple(s for s in SUBJECTS if s not in PILOT)


def subject_entries(manifest,subject):
    rows=[r for r in read_manifest(manifest) if r["subject"]==subject]
    expected={(c,s) for c in CONDITIONS for s in (".eeg",".vhdr",".vmrk")}
    found={(r["condition"],Path(r["path"]).suffix) for r in rows}
    if len(rows)!=9 or found!=expected:
        raise ValueError("Incomplete subject manifest")
    return rows


def verify_subject(root,manifest,subject):
    rows=subject_entries(manifest,subject)
    output=[]
    for row in rows:
        ok,detail=verify(root/row["path"],row)
        output.append(dict(subject=subject,condition=row["condition"],file=Path(row["path"]).name,
                           size_bytes=row["size_bytes"],sha256=row["sha256"],verified=ok,status=detail))
    return output


def stage_path(root,stage,subject):
    return root/stage/f"sub-{subject}"


def write_json(path,meta):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(meta,indent=2))


def screen_subject(data_root,manifest,subject,out):
    status=stage_path(out,"screen-status",subject)
    status.mkdir(parents=True,exist_ok=False)
    verification=verify_subject(data_root,manifest,subject)
    write_csv(status/"verification.csv",verification)
    meta_status=dict(subject=subject,verified_files=sum(r["verified"] for r in verification),
                     stage="screen",status="not_started")
    if not all(r["verified"] for r in verification):
        meta_status["status"]="blocked: missing or invalid source files"
        write_json(status/"status.json",meta_status);return meta_status
    names=None;raw={};eogs={};starts={};qc=[];auxs={}
    for c in CONDITIONS:
        n,x,e,start,aux=full_segment(find_recording(data_root,subject,c),return_aux=True)
        if names is not None and names!=n:raise ValueError("Montage mismatch")
        names=n;raw[c]=x;eogs[c]=e;starts[c]=start;auxs[c]=aux
        screen=channel_screen(x)
        for i,ch in enumerate(n):
            qc.append(dict(subject=subject,condition=c,channel=ch,**{k:a[i].item() for k,a in screen.items()}))
        print(f"{subject} {c}: verified full-segment FIR and resample",flush=True)
    flags=sorted({r["channel"] for r in qc if r["technical_flag"]})
    advisory=sorted({r["channel"] for r in qc if r["advisory_flag"]})
    p=stage_path(out,"validation",subject);p.mkdir(parents=True,exist_ok=False)
    write_csv(p/"channel_qc.csv",qc)
    meta=dict(subject=subject,reference_excluded=flags,rms_advisory=advisory,
        technical_rule="filtered p2p < 1 uV OR (SD < 1 uV AND SD / montage median < .05)",
        reference="mean of recorded scalp channels; same technical exclusions across conditions",
        analysis_targets=list(CHANNELS),auxiliaries_by_condition=auxs,segment_starts_s=starts,
        segment_duration_s=60,sampling_hz=FS,filter_hz=[.1,30],
        stage="extension QC only; no outcome features")
    meta_status.update(reference_excluded=flags,auxiliaries_by_condition=auxs)
    if set(flags)&set(CHANNELS):
        meta["status"]="blocked: technically flagged analysis target"
        meta_status["status"]=meta["status"]
        write_json(p/"run.json",meta);write_json(status/"status.json",meta_status);return meta_status
    target=[names.index(c) for c in CHANNELS];include=np.array([ch not in flags for ch in names])
    prepared=stage_path(out,"pre-ica",subject);prepared.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(prepared/"pre_ica.npz",channels=np.asarray(names),
        **{f"eeg_{c}":raw[c] for c in CONDITIONS},**{f"eog_{c}":eogs[c] for c in CONDITIONS})
    write_json(prepared/"run.json",dict(subject=subject,sampling_hz=FS,segment_starts_s=starts,
        segment_duration_s=60,auxiliaries_by_condition=auxs,source="verified full recording FIR .1–30 Hz, no ocular correction"))
    clean={};held=[];diag=[];thresholds=[]
    for c in CONDITIONS:
        x,e=raw[c],eogs[c]
        avg=recorded_average_reference(x,include)
        y=fit_eog_regression(avg,e).apply(avg,e);clean[c]=y
        for h in blocked_holdout(avg[target],e):
            held.append(dict(subject=subject,condition=c,**h))
        for v,a in (("filter_only",x),("recorded_average",avg),("recorded_average_eog",y)):
            diag.append(dict(subject=subject,**diagnostic_rows(c,v,a[target],e)))
            for limit in (100,150,200):
                t,s=fixed_window_qc(a,FS,target,include,limit)
                thresholds.append(dict(subject=subject,condition=c,variant=v,threshold_uv=limit,
                    target_mask="".join("1" if z else "0" for z in t),scalp_mask="".join("1" if z else "0" for z in s),
                    **{"target_"+k:v for k,v in contiguous_window_summary(t).items()},
                    **{"scalp_"+k:v for k,v in contiguous_window_summary(s).items()}))
    for name,rows in (("heldout",held),("diagnostics",diag),("thresholds",thresholds)):
        write_csv(p/(name+".csv"),rows)
    np.savez_compressed(p/"full_scalp_segments.npz",channels=np.asarray(names),
        **{f"recorded_average_eog_{c}":clean[c] for c in CONDITIONS})
    meta["status"]="complete: fixed candidate QC only"
    write_json(p/"run.json",meta)
    review_subject(data_root,p,stage_path(out,"residual",subject))
    meta_status["status"]="complete: automatic screen; manual review pending"
    write_json(status/"status.json",meta_status)
    return meta_status


def training_feasibility(masks):
    rows=[]
    for name,pool,test in (("first_to_last",np.arange(6),np.arange(6,12)),
                           ("last_to_first",np.arange(6,12),np.arange(6)),
                           ("full_candidate",np.arange(12),np.arange(12))):
        counts=[int(masks[c][pool].sum()) for c in CONDITIONS]
        test_counts=[int(masks[c][test].sum()) for c in CONDITIONS]
        rows.append(dict(fold=name,training_counts=dict(zip(CONDITIONS,counts)),
                         test_counts=dict(zip(CONDITIONS,test_counts)),balanced_count=min(counts),
                         fit_feasible=min(counts)>=2,all_conditions_testable=min(test_counts)>=1))
    return rows


def independent_ols_holdout(subject,out,removed,masks):
    rows=[]
    with np.load(stage_path(out,"pre-ica",subject)/"pre_ica.npz",allow_pickle=False) as f:
        names=list(map(str,f["channels"]));include=np.array([n not in removed for n in names])
        active=[n for n in names if n not in removed];target=[active.index(n) for n in CHANNELS]
        for fold,pool,test_pool in (("first_to_last",np.arange(6),np.arange(6,12)),
                                    ("last_to_first",np.arange(6,12),np.arange(6))):
            if min(int(masks[c][pool].sum()) for c in CONDITIONS)<2:
                continue
            train=balanced_epoch_indices(list(masks.values()),pool)
            for i,c in enumerate(CONDITIONS):
                test=test_pool[masks[c][test_pool]]
                if not len(test):continue
                x=recorded_average_reference(f[f"eeg_{c}"],include)[include];e=f[f"eog_{c}"]
                tx,te=grab(x,test),grab(e,test)
                y=fit_eog_regression(grab(x,train[i]),grab(e,train[i])).apply(tx,te)
                rows.append(dict(subject=subject,condition=c,fold=fold,
                    n_train_epochs=len(train[i]),n_test_epochs=len(test),
                    train_epochs=";".join(map(str,train[i])),test_epochs=";".join(map(str,test)),
                    before_median_abs_eog_r=median_abs_eog_correlation(tx[target],te),
                    after_median_abs_eog_r=median_abs_eog_correlation(y[target],te),
                    rms_ratio=float(np.sqrt(np.mean(y[target]**2)/np.mean(tx[target]**2)))))
    return rows


def compare_subject(subject,out,annotations,skip_ica=False):
    status=stage_path(out,"compare-status",subject)
    status.mkdir(parents=True,exist_ok=False)
    s=json.loads((stage_path(out,"screen-status",subject)/"status.json").read_text())
    result=dict(subject=subject,stage="compare",screen_status=s["status"],
        status="blocked: prior screen incomplete",ols_status="not_run",ica_status="not_run",
        annotation_scope="only supplied reviewed annotations; automated candidates otherwise provisional")
    if not s["status"].startswith("complete"):
        write_json(status/"status.json",result);return result
    meta=json.loads((stage_path(out,"validation",subject)/"run.json").read_text())
    removed=sorted(set(meta["reference_excluded"])|set(EXTRA_EXCLUSIONS.get(subject,[])))
    table=pd.read_csv(annotations,dtype={"subject":str},keep_default_na=False)
    manual={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in table.itertuples()}
    old=pd.read_csv(stage_path(out,"residual",subject)/"epoch_review.csv",keep_default_na=False)
    masks={c:get_epoch_mask(old,subject,c,manual,removed) for c in CONDITIONS}
    train=training_feasibility(masks);result["training_feasibility"]=train
    result["reference_excluded"]=removed
    result["base_ok_counts"]={c:int(masks[c].sum()) for c in CONDITIONS}
    result["manual_annotation_count"]=sum(k[0]==subject for k in manual)
    # Numerical held-out diagnostic is conditional; never a neural preservation proof.
    rows=independent_ols_holdout(subject,out,removed,masks)
    if rows:write_csv(status/"ols_heldout.csv",rows)
    result["ols_heldout_rows"]=len(rows)
    result["ols_both_folds_testable"]=all(r["fit_feasible"] and r["all_conditions_testable"] for r in train[:2])
    if train[-1]["fit_feasible"]:
        try:
            run_ols(subject,out/"pre-ica",out/"validation",out/"residual",annotations,stage_path(out,"ols",subject))
            result["ols_status"]="completed: provisional full model"
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            result["ols_status"]="blocked: "+str(e)
    else:result["ols_status"]="blocked: fewer than two eligible epochs in a condition"
    if skip_ica:result["ica_status"]="not_run: requested comparison scope"
    elif all(r["fit_feasible"] for r in train):
        try:
            run_ica(subject,out/"pre-ica",out/"validation",out/"residual",annotations,stage_path(out,"ica",subject))
            result["ica_status"]="completed: inspect candidate validity and heldout rows"
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            result["ica_status"]="blocked: "+str(e)
    else:result["ica_status"]="blocked: insufficient balanced epochs in at least one fold/full fit"
    result["status"]="complete: feasibility only; review masks, components, and neural signal preservation"
    write_json(status/"status.json",result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",choices=("verify","screen","compare"),required=True)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--manifest",type=Path,default=Path("data/source_manifest.csv"))
    p.add_argument("--annotations",type=Path,default=Path("docs/ARTIFACT_REVIEW_ANNOTATIONS.csv"))
    p.add_argument("--subjects",nargs="+",choices=SUBJECTS)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--skip-ica",action="store_true")
    a=p.parse_args()
    if a.stage=="verify":
        if a.subjects is not None and set(a.subjects)!=set(SUBJECTS):p.error("verify stage requires all ten subjects")
        dest=a.out/"verification.csv"
        if dest.exists():raise FileExistsError("Choose a fresh verification destination")
        a.out.mkdir(parents=True,exist_ok=True)
        rows=[]
        for sub in SUBJECTS:
            group=verify_subject(a.data_root,a.manifest,sub);rows.extend(group)
            print(f"{sub}: {sum(r['verified'] for r in group)}/9 pinned files",flush=True)
        write_csv(dest,rows)
        return int(not all(r["verified"] for r in rows))
    subjects=a.subjects or EXTENSION
    if not set(subjects)<=set(EXTENSION):p.error("screen and compare apply only to the independent extension")
    failed=False
    for sub in subjects:
        try:
            r=screen_subject(a.data_root,a.manifest,sub,a.out) if a.stage=="screen" else compare_subject(sub,a.out,a.annotations,a.skip_ica)
            print(json.dumps(r),flush=True)
        except Exception as e:
            failed=True
            status=stage_path(a.out,a.stage+"-status",sub)
            if not (status/"status.json").exists():
                write_json(status/"status.json",dict(subject=sub,stage=a.stage,status=f"error: {type(e).__name__}: {e}"))
            print(f"{sub}: ERROR {type(e).__name__}: {e}",flush=True)

    return int(failed)

if __name__=="__main__":raise SystemExit(main())
