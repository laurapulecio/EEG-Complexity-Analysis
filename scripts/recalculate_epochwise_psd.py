"""Reconstruct frozen QC selections and recalculate disjoint 5 s epoch spectra.

Raw data and detailed local spectra stay in results/new; no new feature-driven
epoch selection. Exact start/count parity with the published availability table.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording
from eegstudy.artifacts import fit_eog_regression
from eegstudy.reference import contiguous_epochs
from eegstudy.awake_context import centered_epoch_budget
from eegstudy.epochwise_spectral import epochwise_density, band_rows
from cohort_qc_extension import verify_subject
from awake_context_sensitivity import prepare, evaluate, expected_rows, reference_config, FS, N
from ica_pilot import grab

LABEL="frozen_previous"
POLICIES={"expanded":"guarded","buffer_outside_awake":"strict"}
WINDOWS=(5.,2.)
BANDS=("delta","theta","alpha","gap_12_13","beta","broadband")


def read(d,p,**kwargs):
    return pd.read_csv(d/p,dtype={"subject":str},**kwargs)


def validate_selection(ledger, manifest, subject, condition, policy, budget):
    """Compare both the all-eligible count and selected absolute starts."""
    a=ledger[ledger.condition==condition].sort_values("center_relative_epoch").reset_index(drop=True)
    col=POLICIES[policy]
    found=centered_epoch_budget(a[col],a.center_relative_epoch,budget)
    m=manifest[(manifest.subject==subject)&(manifest.reference==LABEL)&(manifest.policy==policy)&(manifest.epoch_budget==budget)]
    if len(m)!=1:raise ValueError("Missing or ambiguous published selection")
    m=m.iloc[0]
    if int(a[col].sum())!=int(m[f"{condition}_eligible_epochs"]):
        raise ValueError("Eligibility count differs from previous run")
    expected=str(m[f"{condition}_selected_epoch_starts_s"])
    expect=[] if expected=="" else [float(s) for s in expected.split(";")]
    starts=[] if found is None else a.start_s.iloc[found].tolist()
    if bool(found is not None)!=bool(m[f"{condition}_available"]) or starts!=expect:
        raise ValueError("Exact selected starts differ from previous run")
    return found


def plot_local_review(path, condition, subject, policy, starts, epochs, eyes, ptp):
    """Provisional local review; figures remain ignored and are not expert certification."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(len(starts),1,figsize=(10,2.0*len(starts)),sharex=True,layout="constrained")
    t=np.arange(N)/FS
    for j,ax in enumerate(np.atleast_1d(axs)):
        for k,ch in enumerate(CHANNELS):ax.plot(t,epochs[j,k]*1e6+100*k,lw=.55)
        for k,ch in enumerate(("VEOG","HEOG")):ax.plot(t,eyes[j,k]*1e6/3+100*(5+k),lw=.5,color="#aa413a")
        ax.set_yticks(100*np.arange(7),[*CHANNELS,"VEOG/3","HEOG/3"],fontsize=7)
        ax.set_title(f"{starts[j]:g} s | maximum scalp residual {ptp[j]:.1f} µV",fontsize=9)
        ax.grid(alpha=.15)
    axs[-1].set_xlabel("Seconds within epoch | EEG offset 100 µV; EOG display /3")
    fig.suptitle(f"{subject} {condition} | {policy} | provisional visual review")
    fig.savefig(path,dpi=115);plt.close(fig)


def run_subject(a,sub,b,c,m,bq,bi,rq,ri,annotations,previous_qc):
    out=a.out/f"sub-{sub}";out.mkdir(parents=True,exist_ok=False)
    source=pd.DataFrame(verify_subject(a.data_root,a.manifest,sub))
    source.to_csv(out/"verification.csv",index=False)
    if not source.verified.all():raise ValueError("Source hash mismatch")
    frozen=reference_config(sub,b,c)[LABEL]
    refs={LABEL:frozen}
    prep={cond:prepare(find_recording(a.data_root,sub,cond),sub,cond,refs) for cond in CONDITIONS}
    expected=expected_rows(sub,LABEL,bq,bi,rq,ri)
    cc,_,ee,status=evaluate(sub,LABEL,prep,frozen[1],annotations,expected)
    if status["parity"] is not True:raise ValueError("Central parity failed")
    qq=pd.DataFrame(cc).sort_values("condition").reset_index(drop=True)
    old=previous_qc[(previous_qc.subject==sub)&(previous_qc.reference==LABEL)].sort_values("condition").reset_index(drop=True)
    pd.testing.assert_frame_equal(qq,old,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-10)
    qq.to_csv(out/"condition_qc.csv",index=False)
    ledger=pd.DataFrame(ee);ledger.to_csv(out/"epoch_qc.csv",index=False)
    # All six/four and strict/expanded selections must match, even if unavailable.
    ix={}
    for policy in POLICIES:
        for budget in (4,6):
            for cond in CONDITIONS:
                ix[(policy,budget,cond)]=validate_selection(ledger,m,sub,cond,policy,budget)
    specs=[];powers=[];epoch_powers=[];chosen=[]
    for cond in CONDITIONS:
        z=prep[cond][LABEL]
        rows=ledger[ledger.condition==cond].sort_values("center_relative_epoch").reset_index(drop=True)
        train=np.flatnonzero(rows.training)
        fit=fit_eog_regression(grab(z["x"],train),grab(z["eog"],train))
        y=fit.apply(z["x"],z["eog"])
        ptp=np.ptp(contiguous_epochs(y,FS,5),axis=2).max(axis=1)*1e6
        np.testing.assert_allclose(ptp,rows.residual_max_ptp_uv,rtol=1e-10,atol=1e-9)
        ep=contiguous_epochs(y[z["target"]],FS,5)
        eyes=contiguous_epochs(z["eog"],FS,5)
        for policy in POLICIES:
            for budget in (4,6):
                if not all(ix[(policy,budget,k)] is not None for k in CONDITIONS):continue
                pick=ix[(policy,budget,cond)]
                starts=rows.start_s.iloc[pick].to_numpy()
                if len(pick)!=budget:raise ValueError("Unequal epoch count")
                col=POLICIES[policy]
                if not rows[col].iloc[pick].all():raise ValueError("Selected rejected epoch")
                if policy=="buffer_outside_awake" and cond!="SED" and rows.center.iloc[pick].any():
                    raise ValueError("Strict awake selection overlaps center")
                for j,i in enumerate(pick):
                    r=rows.iloc[i]
                    chosen.append(dict(subject=sub,policy=policy,epoch_budget=budget,condition=cond,
                        epoch_rank=j+1,start_s=r.start_s,training_overlap=bool(r.training),
                        max_scalp_ptp_uv=r.residual_max_ptp_uv,guarded=bool(r.guarded),strict=bool(r.strict)))
                if budget==4:
                    plot_local_review(out/f"review_{policy}_{cond}.png",cond,sub,policy,starts,ep[pick],eyes[pick],ptp[pick])
                for sec in WINDOWS:
                    f,p,stack,n=epochwise_density(ep[pick],np.round(starts*FS).astype(int),FS,sec)
                    meta=dict(subject=sub,policy=policy,epoch_budget=budget,window_s=sec,condition=cond)
                    grid=(f>=0)&(f<=31) # retain enough for exact band endpoints and plotting
                    for j,frequency in enumerate(f[grid]):
                        row={**meta,"frequency_hz":frequency}
                        row.update({ch:float(p[k,grid][j]*1e12) for k,ch in enumerate(CHANNELS)})
                        specs.append(row)
                    band=band_rows(f,p)
                    for k,ch in enumerate(CHANNELS):
                        row={**meta,"channel":ch,"windows_per_epoch":n}
                        for band_name,(power,rel) in band[k].items():
                            row[f"{band_name}_uv2"]=power*1e12
                            row[f"{band_name}_pct"]=rel*100
                        powers.append(row)
                    # Separate-epoch power observations for variability checks, not independent subjects.
                    for rank,ed in enumerate(stack):
                        for k,ch in enumerate(CHANNELS):
                            eband=band_rows(f,ed[k:k+1])[0]
                            row={**meta,"channel":ch,"epoch_rank":rank+1,"start_s":starts[rank]}
                            for band_name,(power,rel) in eband.items():
                                row[f"{band_name}_uv2"]=power*1e12
                                row[f"{band_name}_pct"]=rel*100
                            epoch_powers.append(row)
        print(f"{sub} {cond}: matched previous selections and recalculated spectra",flush=True)
    for name,data in (("channel_psd",specs),("channel_band_power",powers),("epoch_band_power",epoch_powers),("selection_audit",chosen)):
        if not data:raise ValueError(f"Missing {name}")
        pd.DataFrame(data).to_csv(out/f"{name}.csv",index=False)
    print(f"{sub}: complete with central and expanded QC/start parity",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--manifest",type=Path,default=Path("data/source_manifest.csv"))
    p.add_argument("--baseline",type=Path,default=Path("results/cohort_qc"))
    p.add_argument("--review",type=Path,default=Path("results/electrode_review"))
    p.add_argument("--context",type=Path,default=Path("results/awake_context"))
    p.add_argument("--annotations",type=Path,default=Path("docs/ARTIFACT_REVIEW_ANNOTATIONS.csv"))
    p.add_argument("--subjects",nargs="+")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    manifest=read(a.context,"epochwise_spectral_feasibility.csv",keep_default_na=False)
    eligible=manifest[(manifest.reference==LABEL)&(manifest.policy=="expanded")&(manifest.epoch_budget==4)&manifest.all_conditions_available].subject.tolist()
    subjects=a.subjects or eligible
    if len(set(subjects))!=len(subjects) or not set(subjects)<=set(eligible):
        p.error("Only the frozen previously feasible expanded four-epoch subjects may be calculated")
    b=read(a.baseline,"subject_availability.csv",keep_default_na=False)
    c=read(a.review,"candidate_summary.csv",keep_default_na=False)
    bq=read(a.baseline,"condition_qc.csv")
    bi=read(a.baseline,"interval_sensitivity.csv")
    rq=read(a.review,"refit_condition_qc.csv")
    ri=read(a.review,"refit_interval_summary.csv")
    prev=read(a.context,"condition_qc.csv")
    ann=pd.read_csv(a.annotations,dtype={"subject":str},keep_default_na=False)
    annotations={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in ann.itertuples()}
    failed=False
    for sub in subjects:
        try:run_subject(a,sub,b,c,manifest,bq,bi,rq,ri,annotations,prev)
        except Exception as e:
            failed=True
            print(f"{sub}: ERROR {type(e).__name__}: {e}",flush=True)
    return int(failed)

if __name__=="__main__":raise SystemExit(main())
