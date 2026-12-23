"""Full refit/re-screen on independently reviewed electrode candidates.

Keep the original exclusion set and primary pipeline unchanged. This
alternative tests additional non-target candidates as a *sensitivity*,
and holds recurrent suspect target epochs rather than dropping targets.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.config import CHANNELS,CONDITIONS
from eegstudy.reference import recorded_average_reference,longest_clean_run
from eegstudy.artifacts import fit_eog_regression
from eegstudy.artifact_qc import common_interval,independent_intervals,pad_rejections
from cohort_qc_extension import EXTENSION,stage_path,training_feasibility,independent_ols_holdout
from residual_artifact_review import review_subject
from revised_ols_pilot import run as run_ols
from ica_pilot import get_epoch_mask

def status(path,value):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(value,indent=2))


def alternate_mask_table(review,original_annotations,subject,out):
    table=pd.read_csv(original_annotations,dtype={"subject":str},keep_default_na=False)
    epoch=pd.read_csv(review/"epoch_evidence.csv",dtype={"subject":str})
    meta=json.loads((review/"review.json").read_text())
    for c in CONDITIONS:
        e=epoch[(epoch.condition==c)&epoch.channel.isin(meta["target_holds"])]
        if e.empty:continue
        x=e[(e.pre_local&e.post_local&e.native_local)|e.isolated_jump]
        for ep in sorted(x.epoch.unique()):
            if not ((table.subject==subject)&(table.condition==c)&(table.epoch==ep)).any():
                table.loc[len(table)]={"subject":subject,"condition":c,"epoch":int(ep),"decision":"hold_review",
                    "reason":"Repeated corroborated localized evidence on target; hold for review, not remove electrode."}
    table.to_csv(out,index=False)


def run_subject(subject,data_root,base,evidence,annotations,out):
    r=evidence/f"sub-{subject}"
    m=json.loads((r/"review.json").read_text())
    added=m["proposed_sensitivity_exclusions"];target=m["target_holds"]
    if set(added)&set(CHANNELS):raise ValueError("Target electrode removal forbidden")
    result=dict(subject=subject,extra_reference_excluded=added,target_review_holds=target,
                status="not_run: no recurrent corroborated new candidates",scope="exploratory reference sensitivity; not primary")
    path=stage_path(out,"status",subject)/"status.json"
    if path.exists():raise FileExistsError("Fresh sensitivity output required")
    if not added and not target:status(path,result);return
    orig=stage_path(base,"validation",subject);val=stage_path(out,"validation",subject)
    val.mkdir(parents=True,exist_ok=False)
    meta=json.loads((orig/"run.json").read_text());removed=sorted(set(meta["reference_excluded"])|set(added))
    pre=stage_path(base,"pre-ica",subject)
    with np.load(pre/"pre_ica.npz",allow_pickle=False) as f:
        names=list(map(str,f["channels"]));active=np.array([n not in removed for n in names])
        clean={}
        for c in CONDITIONS:
            x=recorded_average_reference(f[f"eeg_{c}"],active);e=f[f"eog_{c}"]
            clean[c]=fit_eog_regression(x,e).apply(x,e)
        np.savez_compressed(val/"full_scalp_segments.npz",channels=np.array(names),
                            **{f"recorded_average_eog_{c}":clean[c] for c in CONDITIONS})
    meta["reference_excluded"]=removed
    meta["status"]="complete: sensitivity reference and initial regression only"
    meta["stage"]="alternative sensitivity; primary masks not altered"
    status(val/"run.json",meta)
    review=stage_path(out,"residual",subject)
    review_subject(data_root,val,review)
    annotation=stage_path(out,"annotations",subject)/"annotations.csv"
    annotation.parent.mkdir(parents=True,exist_ok=True)
    alternate_mask_table(r,annotations,subject,annotation)
    t=pd.read_csv(annotation,dtype={"subject":str},keep_default_na=False)
    manual={(z.subject,z.condition,int(z.epoch)):dict(decision=z.decision,reason=z.reason) for z in t.itertuples()}
    raw=pd.read_csv(review/"epoch_review.csv",keep_default_na=False)
    masks={c:get_epoch_mask(raw,subject,c,manual,removed) for c in CONDITIONS}
    train=training_feasibility(masks)
    result.update(base_ok_counts={c:int(v.sum()) for c,v in masks.items()},training_feasibility=train,
                  both_folds_testable=all(a["fit_feasible"] and a["all_conditions_testable"] for a in train[:2]))
    held=independent_ols_holdout(subject,base,removed,masks)
    if held:
        pd.DataFrame(held).to_csv(review/"balanced_heldout.csv",index=False)
    result["heldout_rows"]=len(held)
    if not train[-1]["fit_feasible"]:
        result["status"]="blocked: insufficient balanced eligible epochs";status(path,result);return
    ols=stage_path(out,"ols",subject)
    run_ols(subject,base/"pre-ica",out/"validation",out/"residual",annotation,ols)
    decisions=pd.read_csv(ols/"epoch_decisions.csv")
    regular=[];buffered=[]
    for c in CONDITIONS:
        d=decisions[decisions.condition==c].sort_values("epoch");g=d.guarded_ok.to_numpy(bool)
        initial=raw[raw.condition==c].sort_values("epoch")
        event=~initial.technical_ok.to_numpy(bool)|(initial.hf_advisory_channels!="").to_numpy()|(initial.jump_advisory_channels!="").to_numpy()|(initial.max_scalp_ptp_uv>150).to_numpy()
        regular.append(g);buffered.append(g&~pad_rejections(event,neighbors=1))
    rows=[]
    for label,mask in (("recomputed_guard",regular),("extra_5s_advisory_buffer",buffered)):
        for dur in (60,30,20):
            j=common_interval(mask,dur//5);i=independent_intervals(mask,dur//5)
            rows.append(dict(subject=subject,scope="provisional sensitivity",policy=label,duration_s=dur,
                common_start_available=j is not None,independent_available=i is not None,
                common_start_s=5*j[0] if j else None,
                **{f"{c}_start_s":5*i[k][0] if i else None for k,c in enumerate(CONDITIONS)},
                **{f"{c}_longest_s":5*longest_clean_run(mask[k]) for k,c in enumerate(CONDITIONS)}))
    pd.DataFrame(rows).to_csv(ols/"sensitivity_intervals.csv",index=False)
    result["status"]="complete: sensitivity only, no scientific features"
    status(path,result);print(json.dumps(result),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True);p.add_argument("--base-root",type=Path,required=True)
    p.add_argument("--evidence-root",type=Path,required=True);p.add_argument("--annotations",type=Path,required=True)
    p.add_argument("--subjects",nargs="+",choices=EXTENSION,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();failed=False
    for s in a.subjects:
        try:run_subject(s,a.data_root,a.base_root,a.evidence_root,a.annotations,a.out)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            status(stage_path(a.out,"status",s)/"status.json",dict(subject=s,status=f"error: {e}"));failed=True
    raise SystemExit(int(failed))
