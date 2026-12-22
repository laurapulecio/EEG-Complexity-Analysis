"""Summarize cohort QC, distinguishing reviewed pilot from independent automatic screen.

The table records unavailable or untested stages explicitly, never turns a
missing result into a rejected epoch, and never reads feature/outcome files.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.config import SUBJECTS,CONDITIONS
from cohort_qc_extension import PILOT,stage_path
from eegstudy.artifact_qc import common_interval, independent_intervals
from eegstudy.reference import longest_clean_run


def read_json(p):
    return json.loads(p.read_text()) if p.is_file() else {}


def read_csv(p):
    return pd.read_csv(p,keep_default_na=False,dtype={"subject":str}) if p.is_file() else None


def boolean(x):
    if isinstance(x,(bool,np.bool_)):return bool(x)
    if str(x).lower() in ("true","false"):return str(x).lower()=="true"
    raise ValueError(f"Invalid boolean {x!r}")


def available_window(path,duration):
    d=read_csv(path)
    if d is None:return "not_run",None
    d=d[(d.policy=="guarded_ok")&(d.duration_s==duration)]
    if len(d)!=1:raise ValueError(f"Invalid guarded window manifest {path}")
    r=d.iloc[0]
    if not boolean(r.available):return "unavailable",None
    start=int(float(r.start_relative_s))
    if int(float(r.end_relative_s))-start!=duration:raise ValueError("Incorrect duration")
    if not (path.parent/f"guarded_candidate_{duration}s.npz").is_file():
        raise ValueError("Available window without cache")
    return "available",start


def condition_count(d,condition,column):
    if d is None:return None
    rows=d[d.condition==condition]
    if len(rows)!=12:raise ValueError("Expected twelve epochs")
    return int(sum(boolean(x) for x in rows[column]))


def summarize(pilot_root,extension,verify_csv,out):
    out.mkdir(parents=True,exist_ok=False)
    verification=read_csv(verify_csv)
    if verification is None or len(verification)!=90 or verification.file.duplicated().any():
        raise ValueError("Expected verification of 90 distinct source files")
    availability=[];condition_rows=[];heldout=[];interval_rows=[];technical_rows=[]
    for s in SUBJECTS:
        prior=s in PILOT
        v=verification[verification.subject==s]
        if len(v)!=9:raise ValueError("Missing verification")
        n=int(sum(boolean(x) for x in v.verified))
        if prior:
            val=pilot_root/"validation-pilot-v1"/f"sub-{s}"
            review=pilot_root/"residual-review-v1"/f"sub-{s}"
            ols=pilot_root/"revised-ols-v1"/f"sub-{s}"
            ica=pilot_root/"ica-pilot-v1"/f"sub-{s}"
            screen={"status":"completed earlier reviewed pilot"}
            comp={"status":"completed earlier ocular-method pilot","ols_status":"completed","ica_status":"completed"}
        else:
            val=stage_path(extension,"validation",s);review=stage_path(extension,"residual",s)
            ols=stage_path(extension,"ols",s);ica=stage_path(extension,"ica",s)
            screen=read_json(stage_path(extension,"screen-status",s)/"status.json")
            comp=read_json(stage_path(extension,"compare-status",s)/"status.json")
        vm=read_json(val/"run.json");om=read_json(ols/"run.json");im=read_json(ica/"run.json")
        initial=read_csv(review/"epoch_review.csv");od=read_csv(ols/"epoch_decisions.csv");ic=read_csv(ica/"epoch_decisions.csv")
        flags=read_csv(val/"channel_qc.csv");native=read_csv(review/"channel_epochs.csv")
        if flags is not None and native is not None:
            for z in flags.itertuples():
                if not boolean(z.technical_flag):continue
                q=native[(native.condition==z.condition)&(native.channel==z.channel)]
                if len(q)!=12:raise ValueError("Expected native-rate flagged channel review")
                technical_rows.append(dict(subject=s,condition=z.condition,channel=z.channel,
                     filtered_sd_uv=z.sd_uv,filtered_ptp_uv=z.ptp_uv,filtered_sd_ratio=z.sd_ratio,
                     native_technical_epochs=sum(boolean(x) for x in q.technical_flag),
                     native_min_ptp_uv=float(q.raw_ptp_uv.min()),native_max_ptp_uv=float(q.raw_ptp_uv.max()),
                     native_max_plateau_s=float(q.plateau_s.max())))

        row=dict(subject=s,review_scope="reviewed_method_pilot" if prior else "automatic_extension_manual_review_pending",
                 verified_files=n,screen_status=screen.get("status","not_run"),compare_status=comp.get("status","not_run"),
                 filter_technical_exclusions=";".join(vm.get("reference_excluded",[])),
                 candidate_reference_exclusions=";".join(om.get("excluded_scalp",[])),
                 ols_status=comp.get("ols_status","not_run"),ica_status=comp.get("ica_status","not_run"),
                 manual_annotations=comp.get("manual_annotation_count",None),
                 ols_heldout_rows=comp.get("ols_heldout_rows",None),
                 ols_both_folds_testable=comp.get("ols_both_folds_testable",None),
                 ica_full_selected_components=";".join(map(str,im.get("full_candidate",{}).get("selected",[]))),
                 ica_full_converged=im.get("full_candidate",{}).get("converged",None),
                 ica_all_fits_rule_ok=(all(z["converged"] and z["selection_rule_ok"] for z in im["blocked_holdout_models"]) and im["full_candidate"]["converged"] and im["full_candidate"]["selection_rule_ok"]) if "blocked_holdout_models" in im else None)
        for method,path in (("ols",ols),("ica",ica)):
            for dur in (30,20):
                result,start=available_window(path/"matched_windows.csv",dur)
                row[f"{method}_{dur}s"]=result;row[f"{method}_{dur}s_start"]=start
        # Sensitivity only: distinct recordings need not share a relative start.
        # Keep duration and all existing guard flags unchanged; no arrays exported.
        for method,d in (("ols",od),("ica",ic)):
            masks=None if d is None else [np.array([boolean(z) for z in d[d.condition==c].sort_values("epoch").guarded_ok]) for c in CONDITIONS]
            for duration in (60,30,20):
                if masks is None:
                    joint=ind=None
                    stat="not_run"
                else:
                    if any(len(z)!=12 for z in masks):raise ValueError("Expected twelve guarded epochs per condition")
                    joint=common_interval(masks,duration//5)
                    ind=independent_intervals(masks,duration//5)
                    stat="available" if ind is not None else "unavailable"
                interval_rows.append(dict(subject=s,review_scope=row["review_scope"],method=method,
                  duration_s=duration,independent_status=stat,
                  common_start_status=("not_run" if masks is None else "available" if joint else "unavailable"),
                  **{f"{c}_longest_s":int(5*longest_clean_run(masks[i])) if masks is not None else None for i,c in enumerate(CONDITIONS)},
                  **{f"{c}_start_s":ind[i][0]*5 if ind else None for i,c in enumerate(CONDITIONS)}))
        # Diagnostic stricter sensitivity: hold every unresolved amplitude/HF/jump
        # on the earlier full-reference screen plus one adjacent epoch. The
        # existing fitted model is NOT retrained, not an independent protocol.
        if initial is not None and od is not None:
            masks=[]
            for c in CONDITIONS:
                e=initial[initial.condition==c].sort_values("epoch")
                if len(e)!=12:raise ValueError("Invalid raw review")
                flag=(e.max_scalp_ptp_uv>150)|(e.hf_advisory_channels!="")|(e.jump_advisory_channels!="")
                f=np.asarray(flag,dtype=bool)
                padded=f|np.r_[False,f[:-1]]|np.r_[f[1:],False]
                z=od[od.condition==c].sort_values("epoch")
                masks.append(np.array([boolean(x) for x in z.guarded_ok])&~padded)
            for duration in (30,20):
                a=common_interval(masks,duration//5)
                row[f"ols_{duration}s_extra_hold_sensitivity"]="available" if a else "unavailable"
        else:
            row["ols_30s_extra_hold_sensitivity"]=row["ols_20s_extra_hold_sensitivity"]="not_run"
        availability.append(row)
        for c in CONDITIONS:
            e=initial[initial.condition==c] if initial is not None else None
            aux=vm.get("auxiliaries_by_condition",{}).get(c)
            if aux is None and prior:
                aux=read_json(pilot_root/"pre-ica-v1"/f"sub-{s}"/"run.json").get("auxiliaries_by_condition",{}).get(c)
            k=dict(subject=s,condition=c,review_scope=row["review_scope"],
                   emg_available=("EMG" in aux if aux is not None else None),
                   technical_ok_epochs=condition_count(initial,c,"technical_ok"),
                   full_ols_150_pass_epochs=int(sum(boolean(x) and y<=150 for x,y in zip(e.technical_ok,e.max_scalp_ptp_uv))) if e is not None else None,
                   full_ols_ocular_advisory_epochs=condition_count(initial,c,"ocular_advisory"),
                   raw_hf_advisory_epochs=int((e.hf_advisory_channels!="").sum()) if e is not None else None,
                   raw_jump_advisory_epochs=int((e.jump_advisory_channels!="").sum()) if e is not None else None,
                   eog_fit_compromised=any(boolean(x) for x in e.eog_fit_compromised) if e is not None else None,
                   max_full_ols_scalp_ptp_uv=float(e.max_scalp_ptp_uv.max()) if e is not None else None,
                   revised_ols_base_ok=condition_count(od,c,"base_ok"),revised_ols_guarded_ok=condition_count(od,c,"guarded_ok"),
                   ica_guarded_ok=condition_count(ic,c,"guarded_ok"))
            condition_rows.append(k)
        # On common evaluable ICA folds only, preserve equal comparison rows.
        d=read_csv(ica/"heldout_diagnostics.csv")
        if d is not None:
            good={f["fold"] for f in im["blocked_holdout_models"] if f["converged"] and f["selection_rule_ok"]}
            d=d[d.fold.isin(good)]
            if len(d):
                x=d.pivot(index=["condition","fold"],columns="method",values="median_abs_eog_r").dropna()
                heldout.append(dict(subject=s,scope="common_valid_ICA_OLS_folds",n_condition_fold_rows=len(x),
                    average_mean=float(x["average"].mean()),ols_mean=float(x["heldout_OLS"].mean()),
                    ica_mean=float(x["heldout_ICA"].mean()),ols_lower_rows=int((x.heldout_OLS<x.heldout_ICA).sum())))
        if not prior:
            d=read_csv(stage_path(extension,"compare-status",s)/"ols_heldout.csv")
            if d is not None:
                heldout.append(dict(subject=s,scope="independent_balanced_OLS_folds",n_condition_fold_rows=len(d),
                    average_mean=float(d.before_median_abs_eog_r.mean()),ols_mean=float(d.after_median_abs_eog_r.mean()),
                    ica_mean=None,ols_lower_rows=None))
    pd.DataFrame(availability).to_csv(out/"subject_availability.csv",index=False)
    pd.DataFrame(condition_rows).to_csv(out/"condition_qc.csv",index=False)
    pd.DataFrame(heldout).to_csv(out/"heldout_summary.csv",index=False)
    pd.DataFrame(interval_rows).to_csv(out/"interval_sensitivity.csv",index=False)
    pd.DataFrame(technical_rows).to_csv(out/"technical_flags.csv",index=False)
    print(pd.DataFrame(availability)[["subject","review_scope","verified_files","ols_30s","ols_20s","ica_30s","ica_20s"]].to_string(index=False))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--extension-root",required=True,type=Path)
    p.add_argument("--verification",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();summarize(a.pilot_root,a.extension_root,a.verification,a.out)
