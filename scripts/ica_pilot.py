"""Balanced joint-condition ocular ICA sensitivity with blocked held-out assessment."""
import argparse,csv,json,warnings
from pathlib import Path
import numpy as np
import pandas as pd
import mne
from mne.preprocessing import ICA
from eegstudy.config import CHANNELS,CONDITIONS
from eegstudy.reference import recorded_average_reference,contiguous_epochs
from eegstudy.artifacts import fit_eog_regression,median_abs_eog_correlation
from eegstudy.artifact_qc import pad_rejections,common_interval
from eegstudy.ica_qc import balanced_epoch_indices,ocular_component_scores,select_ocular_components
from reference_review import write_csv

FS=250.;N_EPOCH=12;EPOCH_S=5;N=1250
FRONT=("Fp1","Fp2","Fpz","AF3","AF4","AFz")
BACK=("O1","O2","Oz","PO3","PO4","POz","PO7","PO8")
EXTRA_EXCLUSIONS={"1046":["Iz"]}  # observed pilot sensitivity only; user authorized provisional exclusion
RULES=dict(n_components=20,method="picard",random_state=42,fit_highpass_hz=1.,max_iter=1000,
   ocular_abs_r=.35,frontal_posterior_map_rms_ratio=1.5,max_ocular_components=3,
   known_probable_padding_epochs=1,epoch_s=5,matched_durations_s=[30,20])

def get_epoch_mask(rows,subject,condition,manual,removed):
    x=rows[rows.condition==condition].sort_values("epoch")
    if len(x)!=N_EPOCH:raise ValueError("Expected 12 prior QC epochs")
    known=np.array([manual.get((subject,condition,i),{}).get("decision")=="reject_probable" for i in range(N_EPOCH)])
    # HF and raw jump remain excluded/held independently of ICA. Ocular flags may be reassessed.
    other=(x.hf_advisory_channels!="").to_numpy()|(x.jump_advisory_channels!="").to_numpy()
    for i in range(N_EPOCH):
        r=manual.get((subject,condition,i),{})
        if r.get("decision")=="hold_review":
            # Only clear Iz-specific hold when Iz is actually excluded from entire montage.
            if not ("Iz" in removed and r.get("reason","").startswith("Iz ")):other[i]=True
    return x.technical_ok.to_numpy(dtype=bool)&~pad_rejections(known,neighbors=1)&~other

def grab(a,inds):
    return np.concatenate([a[:,i*N:(i+1)*N] for i in inds],axis=1)

def ocular_flags(y,eog,target):
    x=contiguous_epochs(y[target],FS,EPOCH_S);e=contiguous_epochs(eog,FS,EPOCH_S)
    flags=[];corr=[]
    for a,b in zip(x,e):
        r=np.abs(np.corrcoef(np.vstack([a,b]))[:len(target),len(target):])
        max_r=np.max(r,axis=0);p=np.ptp(b,axis=1)*1e6
        flags.append(bool(((p>100)&(max_r>.5)).any()))
        corr.append(float(np.median(r,axis=0).mean()))
    return np.array(flags),np.array(corr)

def fit_model(raws,high,eyes,train,front,back):
    # Concatenate training samples only for a spatial model, never for a temporal metric or filtering.
    d=np.concatenate([grab(high[c].get_data(),train[i]) for i,c in enumerate(CONDITIONS)],axis=1)
    high_raw=mne.io.RawArray(d,high[next(iter(CONDITIONS))].info.copy(),verbose="ERROR")
    if np.linalg.matrix_rank(d)<RULES["n_components"]:raise ValueError("Insufficient rank for fixed ICA dimension")
    ica=ICA(n_components=RULES["n_components"],method=RULES["method"],random_state=42,max_iter=1000,
        fit_params=dict(ortho=True,extended=True),verbose="ERROR")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always");ica.fit(high_raw,verbose="ERROR")
    messages=[str(a.message) for a in w]
    converged=int(ica.n_iter_)<RULES["max_iter"] and not any("converg" in m.lower() for m in messages)
    low=np.concatenate([grab(raws[c].get_data(),train[i]) for i,c in enumerate(CONDITIONS)],axis=1)
    aux=np.concatenate([grab(eyes[c],train[i]) for i,c in enumerate(CONDITIONS)],axis=1)
    raw_low=mne.io.RawArray(low,raws[next(iter(CONDITIONS))].info.copy(),verbose="ERROR")
    s=ica.get_sources(raw_low).get_data()
    maps=ica.get_components()
    r,ratio=ocular_component_scores(s,aux,maps,front,back)
    candidates,okay=select_ocular_components(r,ratio)
    subset=candidates if okay and converged else []
    return ica,subset,r,ratio,converged,okay,messages

def apply(ica,raw,components):
    return ica.apply(raw.copy(),exclude=components,verbose="ERROR").get_data()

def evaluate_fold(subject,fold,raws,high,eyes,target,front,back,masks,train_pool,test_pool):
    train=balanced_epoch_indices(list(masks.values()),train_pool)
    ica,subset,r,ratio,converged,okay,msg=fit_model(raws,high,eyes,train,front,back)
    component_rows=[dict(subject=subject,fold=fold,component=i,abs_veog_r=float(r[i,0]),abs_heog_r=float(r[i,1]),
       frontal_posterior_ratio=float(ratio[i]),selected=i in subset,converged=converged,selection_rule_ok=okay)
       for i in range(len(r))]
    before=[];roundtrip=[]
    for i,c in enumerate(CONDITIONS):
        a=raws[c].get_data();b=eyes[c]
        # No excluded components must reconstruct original data to numerical precision.
        err=float(np.max(np.abs(apply(ica,raws[c],[])-a))*1e6);roundtrip.append(err)
        if err>1e-5:raise ValueError(f"ICA roundtrip unexpectedly changed EEG: {err} uV")
        test=np.array(test_pool)[masks[c][test_pool]]
        if not len(test):continue
        x=grab(a,test);e=grab(b,test)
        model=fit_eog_regression(grab(a,train[i]),grab(b,train[i]))
        y=grab(apply(ica,raws[c],subset),test)
        z=model.apply(x,e)
        for label,v in (("average",x),("heldout_OLS",z),("heldout_ICA",y)):
            before.append(dict(subject=subject,fold=fold,condition=c,method=label,train_epochs=";".join(map(str,train[i])),
                test_epochs=";".join(map(str,test)),n_train_epochs=len(train[i]),n_test_epochs=len(test),
                removed_components=";".join(map(str,subset)) if label=="heldout_ICA" else "",
                median_abs_eog_r=median_abs_eog_correlation(v[target],e),
                rms_uv=float(np.sqrt(np.mean(v[target]**2))*1e6),
                rms_ratio=float(np.sqrt(np.mean(v[target]**2)/np.mean(x[target]**2))),
                change_rms_uv=float(np.sqrt(np.mean((v[target]-x[target])**2))*1e6)))
    meta=dict(fold=fold,train_epochs_per_condition=[a.tolist() for a in train],selected=subset,converged=converged,selection_rule_ok=okay,
        iterations=int(ica.n_iter_),warnings=msg,roundtrip_max_uv=max(roundtrip))
    return before,component_rows,meta

def plot_components(ica,subset,r,ratio,out,raws,eyes,train):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    order=sorted(range(len(r)),key=lambda i:np.max(r[i]),reverse=True)
    show=list(dict.fromkeys(subset+order[:5]))
    fig=ica.plot_components(picks=show,show=False,title="Selected or highest training EOG-correlation components")
    if isinstance(fig,list):
        for i,f in enumerate(fig):f.savefig(out/f"ica_topographies_{i}.png",dpi=140);plt.close(f)
    else:fig.savefig(out/"ica_topographies.png",dpi=140);plt.close(fig)
    # Show the highest EOG-excursion 5 s *training* epoch, without feature selection.
    choices=[(float(np.ptp(eyes[c][:,ep*N:(ep+1)*N],axis=1).max()),c,int(ep)) for i,c in enumerate(CONDITIONS) for ep in train[i]]
    _,c,ep=max(choices,key=lambda a:a[0]);x=ica.get_sources(raws[c]).get_data()[:,ep*N:(ep+1)*N];e=eyes[c][:,ep*N:(ep+1)*N]*1e6
    fig,axs=plt.subplots(len(show)+2,1,figsize=(9,1.4*(len(show)+2)),sharex=True)
    t=np.arange(N)/FS
    for j,i in enumerate(show):
        axs[j].plot(t,x[i],lw=.7);axs[j].set_ylabel(f"IC{i}"+(" *" if i in subset else ""))
        axs[j].set_title(f"|r|={r[i].max():.2f}, front/back={ratio[i]:.2f}",fontsize=8)
    for j,n in enumerate(("VEOG","HEOG")):axs[len(show)+j].plot(t,e[j],lw=.7);axs[len(show)+j].set_ylabel(n+" µV")
    axs[-1].set_xlabel("Seconds");fig.suptitle(f"Training example {c} {ep*5}–{ep*5+5}s; * candidate ocular IC")
    fig.tight_layout();fig.savefig(out/"ica_training_example.png",dpi=140);plt.close(fig)

def run_subject(subject,pre,pilot_root,review_root,annotation_path,out):
    if out.exists():raise ValueError("Use fresh output directory")
    out.mkdir(parents=True)
    p=pilot_root/f"sub-{subject}";meta=json.loads((p/"run.json").read_text())
    removed=sorted(set(meta["reference_excluded"])|set(EXTRA_EXCLUSIONS.get(subject,[])))
    table=pd.read_csv(annotation_path,dtype={"subject":str},keep_default_na=False)
    manual={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in table.itertuples()}
    rows=pd.read_csv(review_root/f"sub-{subject}"/"epoch_review.csv",keep_default_na=False)
    masks={c:get_epoch_mask(rows,subject,c,manual,removed) for c in CONDITIONS}
    raws={};high={};eyes={}
    with np.load(pre/f"sub-{subject}"/"pre_ica.npz",allow_pickle=False) as f:
        all_names=list(map(str,f["channels"]));active=np.array([ch not in removed for ch in all_names])
        names=[n for n in all_names if n not in removed]
        if not set(CHANNELS)<=set(names):raise ValueError("Excluded analysis target")
        target=[names.index(n) for n in CHANNELS];front=[names.index(n) for n in FRONT if n in names];back=[names.index(n) for n in BACK if n in names]
        info=mne.create_info(names,FS,"eeg")
        info.set_montage(mne.channels.make_standard_montage("standard_1005"),on_missing="raise")
        for c in CONDITIONS:
            a=recorded_average_reference(f[f"eeg_{c}"],active)[active]
            eyes[c]=f[f"eog_{c}"]
            raws[c]=mne.io.RawArray(a,info.copy(),verbose="ERROR")
            high[c]=raws[c].copy().filter(1.,None,verbose="ERROR")
    diagnostics=[];scores=[];folds=[]
    for name,train_pool,test_pool in (("first_to_last",np.arange(6),np.arange(6,12)),("last_to_first",np.arange(6,12),np.arange(6))):
        a,b,m=evaluate_fold(subject,name,raws,high,eyes,target,front,back,masks,train_pool,test_pool)
        diagnostics.extend(a);scores.extend(b);folds.append(m)
        print(f"{subject} {name}: selected {m['selected']}; train {m['train_epochs_per_condition']}; converge={m['converged']}",flush=True)
    train=balanced_epoch_indices(list(masks.values()),np.arange(12))
    ica,subset,r,ratio,converged,okay,msg=fit_model(raws,high,eyes,train,front,back)
    for i in range(len(r)):scores.append(dict(subject=subject,fold="full_candidate",component=i,abs_veog_r=float(r[i,0]),abs_heog_r=float(r[i,1]),
           frontal_posterior_ratio=float(ratio[i]),selected=i in subset,converged=converged,selection_rule_ok=okay))
    plot_components(ica,subset,r,ratio,out,raws,eyes,train)
    candidate={};decisions=[];window_rows=[];roundtrip=[]
    for c in CONDITIONS:
        a=raws[c].get_data()
        err=float(np.max(np.abs(apply(ica,raws[c],[])-a))*1e6);roundtrip.append(err)
        if err>1e-5:raise ValueError("Full ICA roundtrip failed")
        y=apply(ica,raws[c],subset);candidate[c]=y
        ocular,cor=ocular_flags(y,eyes[c],target);orig_ocular,orig_cor=ocular_flags(a,eyes[c],target)
        ep=contiguous_epochs(y,FS,EPOCH_S);ptp=np.ptp(ep,axis=2)*1e6
        fit_ok=converged and okay and all(f["converged"] and f["selection_rule_ok"] for f in folds)
        amp=masks[c] & (ptp<=150.).all(axis=1) & fit_ok
        guard=amp&~ocular
        for j in range(12):
            decisions.append(dict(subject=subject,condition=c,epoch=j,base_ok=bool(masks[c][j]),
                 candidate_model_ok=fit_ok,max_scalp_ptp_uv=float(ptp[j].max()),ocular_advisory_before=bool(orig_ocular[j]),
                 ocular_advisory_after=bool(ocular[j]),median_eog_r_before=float(orig_cor[j]),median_eog_r_after=float(cor[j]),
                 amplitude_screen_ok=bool(amp[j]),guarded_ok=bool(guard[j])))
    for policy in ("amplitude_screen_ok","guarded_ok"):
        masks2=[[r[policy] for r in decisions if r["condition"]==c] for c in CONDITIONS]
        for duration in RULES["matched_durations_s"]:
            interval=common_interval(masks2,duration//5)
            window_rows.append(dict(subject=subject,policy=policy,duration_s=duration,available=interval is not None,
                start_relative_s=interval[0]*5 if interval else None,end_relative_s=interval[1]*5 if interval else None))
            if interval is not None and policy=="guarded_ok":
                l,h=[i*N for i in interval]
                np.savez_compressed(out/f"guarded_candidate_{duration}s.npz",channels=np.array(CHANNELS),**{c:candidate[c][target,l:h] for c in CONDITIONS})
    write_csv(out/"heldout_diagnostics.csv",diagnostics);write_csv(out/"component_scores.csv",scores);write_csv(out/"epoch_decisions.csv",decisions);write_csv(out/"matched_windows.csv",window_rows)
    (out/"run.json").write_text(json.dumps(dict(subject=subject,excluded_scalp=removed,rules=RULES,blocked_holdout_models=folds,
         full_candidate=dict(selected=subset,converged=converged,selection_rule_ok=okay,iterations=int(ica.n_iter_),
            warnings=msg,train_epochs_per_condition=[a.tolist() for a in train],roundtrip_max_uv=max(roundtrip)),
         status="exploratory ocular ICA, no muscle IC automatically removed, candidates not final clean EEG"),indent=2))
    np.savez_compressed(out/"ica_candidate_scalp.npz",channels=np.array(names),**candidate)
    print(f"{subject} full ICA: selected {subset}; converge {converged}; finished",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--pre-root",required=True,type=Path);p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--review-root",required=True,type=Path);p.add_argument("--annotations",required=True,type=Path)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    for subject in a.subjects:run_subject(subject,a.pre_root,a.pilot_root,a.review_root,a.annotations,a.out/f"sub-{subject}")
