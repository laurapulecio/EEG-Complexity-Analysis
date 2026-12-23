"""Extend awake window search with fixed center-trained OLS and unchanged guards.

No inferred features; local per-epoch ledgers; compact feasibility-only summaries.
"""
import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd

from eegstudy.artifact_qc import raw_technical_screen, pad_rejections
from eegstudy.artifacts import fit_eog_regression
from eegstudy.awake_context import center_grid, frozen_log_z, manual_holds, nearest_window
from eegstudy.config import CHANNELS, CONDITIONS, SUBJECTS
from eegstudy.ica_qc import balanced_epoch_indices
from eegstudy.io import find_recording, validate_triplet
from eegstudy.reference import auxiliary_types, recorded_average_reference, longest_clean_run, contiguous_epochs
from cohort_qc_extension import verify_subject
from residual_artifact_review import band_rms
from ica_pilot import ocular_flags, grab

FS = 250
N = 1250


def prepare(header, subject, condition, refs):
    validate_triplet(header)
    raw = mne.io.read_raw_brainvision(str(header), preload=False, verbose="ERROR")
    native = raw.info["sfreq"]
    aux = auxiliary_types(raw.ch_names)
    raw.set_channel_types(aux, verbose="ERROR")
    names = [c for c,t in zip(raw.ch_names,raw.get_channel_types()) if t=="eeg"]
    if not set(CHANNELS) <= set(names):
        raise ValueError("Missing target")
    picks = names+["VEOG","HEOG"]
    filt = raw.copy().pick(picks).reorder_channels(picks).load_data(verbose="ERROR")
    filt.filter(.1,30.,picks=picks,method="fir",fir_design="firwin",n_jobs=1,verbose="ERROR")
    filt.resample(FS,n_jobs=1,verbose="ERROR")
    center = (filt.n_times-12*N)//2
    starts, ids = center_grid(filt.n_times,N,center,condition!="SED")
    left,right = starts[0],starts[-1]+N
    data = filt.get_data(start=int(left),stop=int(right))
    if not np.isfinite(data).all(): raise ValueError("Nonfinite filtered data")
    del filt
    include = {k:np.array([n not in v[0] for n in names]) for k,v in refs.items()}
    qrows=[]; hr={k:[] for k in refs}; ratios={k:[] for k in refs}
    for start in starts:
        pos=round(start/FS*native)
        size=round(5*native)
        x=raw.get_data(picks=picks,start=pos,stop=pos+size)
        if x.shape[1]!=size: raise ValueError("Short native epoch")
        qrows.append(raw_technical_screen(x,native))
        for k in refs:
            b,r=band_rms(recorded_average_reference(x[:len(names)],include[k]),native)
            hr[k].append(b);ratios[k].append(r)
    center_mask=(ids>=0)&(ids<12)
    eog_bad=np.array([q["technical_flag"][-2:].any() for q in qrows])
    eye=data[len(names):]
    output={}
    for k, (screen_removed, final_removed) in refs.items():
        if (set(screen_removed)|set(final_removed)) & set(CHANNELS):
            raise ValueError("Target removal forbidden")
        if not set(screen_removed+final_removed)<=set(names): raise ValueError("Unknown reference exclusion")
        inc=include[k]
        use=np.array([n not in final_removed for n in names])
        target=[n for n in np.flatnonzero(use)]
        final_names=[names[j] for j in target]
        target=[final_names.index(n) for n in CHANNELS]
        scalp_bad=np.array([q["technical_flag"][:len(names)][inc].any() for q in qrows])
        jump=np.array([q["jump_advisory"][np.r_[inc,True,True]].any() for q in qrows])
        hz=frozen_log_z(hr[k],center_mask);rz=frozen_log_z(ratios[k],center_mask)
        hf=((hz[:,inc]>5)&(rz[:,inc]>5)).any(axis=1)
        central_bad = scalp_bad[center_mask]
        center_technical = ~pad_rejections(central_bad,neighbors=1)
        compromised=bool(eog_bad[center_mask].any())
        if compromised: center_technical[:]=False
        # Initial full-center OLS uses screen reference, not later Iz removal.
        initial=recorded_average_reference(data[:len(names)],inc)[inc]
        def center_signal(a): return grab(a,np.flatnonzero(center_mask))
        initial_y=fit_eog_regression(center_signal(initial),center_signal(eye)).apply(initial,eye) if not compromised else None
        initial_ptp=np.full(len(ids),np.nan) if initial_y is None else np.ptp(contiguous_epochs(initial_y,FS,5),axis=2).max(axis=1)*1e6
        final=recorded_average_reference(data[:len(names)],use)[use]
        output[k] = dict(ids=ids, starts=starts, duration_s=raw.n_times/native, center=center_mask,
            x=final, eog=eye, target=target, compromised=compromised, center_technical=center_technical,
            technical=~pad_rejections(scalp_bad|eog_bad,neighbors=1), hf=hf, jump=jump, initial_ptp=initial_ptp,
            initial_technical=~pad_rejections(scalp_bad|eog_bad,neighbors=1))
    print(f"{subject} {condition}: {len(ids)} epochs screened",flush=True)
    return output


def parity(condition, mask, expected):
    """Compare previous longest passing run and number accepted, not just availability."""
    a=expected[expected.condition==condition].iloc[0]
    return bool((not pd.isna(a.guarded_epochs)) and int(a.guarded_epochs)==mask.sum()
                and int(a.longest_s)==5*longest_clean_run(mask))


def reference_config(subject, baseline, candidates):
    b=baseline[baseline.subject==subject].iloc[0]
    def split(s):return str(s).split(";") if s else []
    old=split(b.filter_technical_exclusions)
    final=split(b.candidate_reference_exclusions) or old
    refs={"frozen_previous":(old,final)}
    cand=candidates[candidates.subject==subject]
    if not cand.empty and cand.iloc[0].extra_sensitivity_excluded:
        extra=sorted(set(old+split(cand.iloc[0].extra_sensitivity_excluded)))
        refs["extra_reference_sensitivity"]=(extra,extra)
    return refs


def expected_rows(subject, label, baseline_qc, base_intervals, refit_qc, refit_intervals):
    if label=="frozen_previous":
        a=baseline_qc[baseline_qc.subject==subject][["condition","revised_ols_guarded_ok"]].rename(columns={"revised_ols_guarded_ok":"guarded_epochs"})
        b=base_intervals[(base_intervals.subject==subject)&(base_intervals.method=="ols")&(base_intervals.duration_s==20)]
    else:
        a=refit_qc[refit_qc.subject==subject][["condition","refit_guarded_epochs"]].rename(columns={"refit_guarded_epochs":"guarded_epochs"})
        b=refit_intervals[(refit_intervals.subject==subject)&(refit_intervals.policy=="recomputed_guard")&(refit_intervals.duration_s==20)]
    a=a.copy()
    a["longest_s"]=[float(b.iloc[0][f"{c}_longest_s"]) if len(b) else np.nan for c in a.condition]
    return a


def evaluate(subject, label, prepared, removed, annotations, expected):
    order=list(CONDITIONS)
    center_bases=[]; rows=[]; intervals=[];condition_rows=[]
    for c in order:
        z=prepared[c][label];center=z["center"]
        cm=manual_holds(z["ids"][center],subject,c,annotations,removed)
        cb=z["center_technical"]&~z["hf"][center]&~z["jump"][center]&~cm
        center_bases.append(cb)
    try:
        train=balanced_epoch_indices(center_bases,np.arange(12))
    except ValueError:
        return [], [], [], dict(subject=subject,reference=label,status="blocked: insufficient center training",parity="not_run",
                                **{f"{c}_train_eligible":int(m.sum()) for c,m in zip(order,center_bases)})
    masks={};parities=[]
    for k,c in enumerate(order):
        z=prepared[c][label];ids=z["ids"];center=z["center"];central=np.flatnonzero(center)
        # Original center train set only; same regression applied over the larger grid.
        train_indices=central[train[k]]
        m=fit_eog_regression(grab(z["x"],train_indices),grab(z["eog"],train_indices))
        y=m.apply(z["x"],z["eog"])
        ptp=np.ptp(contiguous_epochs(y,FS,5),axis=2).max(axis=1)*1e6
        ocular,corr=ocular_flags(y,z["eog"],z["target"])
        amp=ptp<=150
        old=center_bases[k]&amp[center]&~ocular[center]&np.isfinite(corr[center])
        parities.append(parity(c,old,expected))
        holds=manual_holds(ids,subject,c,annotations,removed)
        expanded=z["technical"]&~z["hf"]&~z["jump"]&~holds&amp&~ocular&np.isfinite(corr)
        if z["compromised"]:expanded[:]=False
        # No original rejected center epoch can re-enter by expanded screening.
        expanded[center] &= old
        buffer=pad_rejections(~z["initial_technical"]|z["hf"]|z["jump"]|(z["initial_ptp"]>150)|~np.isfinite(z["initial_ptp"]),neighbors=1)
        stricter=expanded&~buffer
        if c!="SED":stricter &= ~center
        masks[c]={"center":np.isin(ids,ids[center][old]),"expanded":expanded,"buffer_outside_awake":stricter}
        condition_rows.append(dict(subject=subject,reference=label,condition=c,recording_duration_s=z["duration_s"],epochs_screened=len(ids),
                center_train_epochs=len(train[k]),center_guarded_epochs=int(old.sum()),center_longest_s=5*longest_clean_run(old),
                center_parity=parities[-1],expanded_guarded_epochs=int(expanded.sum()),expanded_longest_s=5*longest_clean_run(expanded),
                strict_longest_s=5*longest_clean_run(stricter)))
        for j,id_ in enumerate(ids):
            rows.append(dict(subject=subject,reference=label,condition=c,center_relative_epoch=int(id_),start_s=z["starts"][j]/FS,
                             center=bool(center[j]),training=bool(j in train_indices),technical_ok=bool(z["technical"][j]),
                             hf=bool(z["hf"][j]),jump=bool(z["jump"][j]),manual_hold=bool(holds[j]),residual_max_ptp_uv=float(ptp[j]),
                             ocular=bool(ocular[j]),guarded=bool(expanded[j]),strict=bool(stricter[j])))
    if not all(parities):
        return condition_rows, [], rows, dict(subject=subject,reference=label,status="blocked: central QC parity mismatch",parity=False)
    for policy in ("center","expanded","buffer_outside_awake"):
        for duration in (20,30,60):
            selections={c:nearest_window(masks[c][policy],prepared[c][label]["ids"],duration//5) for c in order}
            out=dict(subject=subject,reference=label,policy=policy,duration_s=duration,all_conditions_available=all(v is not None for v in selections.values()))
            for c,s in selections.items():
                z=prepared[c][label];count=duration//5
                out[f"{c}_start_s"]=None if s is None else float(z["starts"][s]/FS)
                out[f"{c}_available"]=s is not None
                out[f"{c}_center_overlap_s"]=None if s is None else int(z["center"][s:s+count].sum()*5)
                out[f"{c}_training_overlap_s"]=None if s is None else sum(5 for j in range(s,s+count) if j in np.flatnonzero(z["center"])[train[order.index(c)]])
            intervals.append(out)
    return condition_rows,intervals,rows,dict(subject=subject,reference=label,status="complete: exploratory QC only",parity=True)


def run_subject(a,sub,baseline,candidates,annotations,bq,bi,rq,ri):
    out=a.out/f"sub-{sub}"
    out.mkdir(parents=True,exist_ok=False)
    verified=verify_subject(a.data_root,a.manifest,sub)
    pd.DataFrame(verified).to_csv(out/"verification.csv",index=False)
    if not all(r["verified"] for r in verified):raise ValueError("Source verification failed")
    refs=reference_config(sub,baseline,candidates)
    prepared={}
    for c in CONDITIONS:
        prepared[c]=prepare(find_recording(a.data_root,sub,c),sub,c,refs)
    conditions=[];intervals=[];epochs=[];status=[]
    for k,(_,removed) in refs.items():
        e=expected_rows(sub,k,bq,bi,rq,ri)
        cc,ii,ee,ss=evaluate(sub,k,prepared,removed,annotations,e)
        conditions+=cc;intervals+=ii;epochs+=ee;status.append(ss)
        print(ss,flush=True)
    for name,rows in (("condition_qc",conditions),("intervals",intervals),("epoch_qc",epochs),("status",status)):
        if rows:pd.DataFrame(rows).to_csv(out/f"{name}.csv",index=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--manifest",type=Path,default=Path("data/source_manifest.csv"))
    p.add_argument("--annotations",type=Path,default=Path("docs/ARTIFACT_REVIEW_ANNOTATIONS.csv"))
    p.add_argument("--baseline",type=Path,default=Path("results/cohort_qc"))
    p.add_argument("--reference-review",type=Path,default=Path("results/electrode_review"))
    p.add_argument("--subjects",nargs="+",choices=SUBJECTS,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    def read(d,p,**kwargs):return pd.read_csv(d/p,dtype={"subject":str},**kwargs)
    baseline=read(a.baseline,"subject_availability.csv",keep_default_na=False)
    candidates=read(a.reference_review,"candidate_summary.csv",keep_default_na=False)
    bq=read(a.baseline,"condition_qc.csv");bi=read(a.baseline,"interval_sensitivity.csv")
    rq=read(a.reference_review,"refit_condition_qc.csv");ri=read(a.reference_review,"refit_interval_summary.csv")
    m=pd.read_csv(a.annotations,dtype={"subject":str},keep_default_na=False)
    annotations={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in m.itertuples()}
    failed=False
    for sub in a.subjects:
        try:run_subject(a,sub,baseline,candidates,annotations,bq,bi,rq,ri)
        except Exception as e:
            print(f"{sub}: ERROR {type(e).__name__}: {e}",flush=True)
            failed=True
    return int(failed)


if __name__=="__main__":raise SystemExit(main())
