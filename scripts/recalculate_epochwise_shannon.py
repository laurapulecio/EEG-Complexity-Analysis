"""Reconstruct PSD-matched epochs and compute pooled amplitude Shannon entropy."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording
from eegstudy.artifacts import fit_eog_regression
from eegstudy.reference import contiguous_epochs
from eegstudy.epochwise_spectral import epochwise_density, band_rows
from eegstudy.epochwise_entropy import epoch_shannon, standardize_epochs, shared_edges
from cohort_qc_extension import verify_subject
from awake_context_sensitivity import prepare, evaluate, expected_rows, reference_config, FS, N
from ica_pilot import grab
from recalculate_epochwise_psd import LABEL, POLICIES, read, validate_selection

BINS=(50,100,200)


def reconstruct_frozen_groups(a,sub,b,c,m,bq,bi,rq,ri,annotations,previous_qc,psd_audit,psd_bands):
    out=a.out/f"sub-{sub}";out.mkdir(parents=True,exist_ok=False)
    source=pd.DataFrame(verify_subject(a.data_root,a.manifest,sub))
    if not source.verified.all() or len(source)!=9:raise ValueError("Source hash/recording mismatch")
    source.to_csv(out/"verification.csv",index=False)
    frozen=reference_config(sub,b,c)[LABEL]
    prep={cond:prepare(find_recording(a.data_root,sub,cond),sub,cond,{LABEL:frozen}) for cond in CONDITIONS}
    expected=expected_rows(sub,LABEL,bq,bi,rq,ri)
    cc,_,ee,status=evaluate(sub,LABEL,prep,frozen[1],annotations,expected)
    if status["parity"] is not True:raise ValueError("Central parity failed")
    qq=pd.DataFrame(cc).sort_values("condition").reset_index(drop=True)
    old=previous_qc[(previous_qc.subject==sub)&(previous_qc.reference==LABEL)].sort_values("condition").reset_index(drop=True)
    pd.testing.assert_frame_equal(qq,old,check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-10)
    ledger=pd.DataFrame(ee)
    ledger.to_csv(out/"epoch_qc.csv",index=False)
    ix={}
    for policy in POLICIES:
        for budget in (4,6):
            for cond in CONDITIONS:
                ix[policy,budget,cond]=validate_selection(ledger,m,sub,cond,policy,budget)

    chosen=[];groups={};psd_checks=[]
    for cond in CONDITIONS:
        z=prep[cond][LABEL]
        rows=ledger[ledger.condition==cond].sort_values("center_relative_epoch").reset_index(drop=True)
        train=np.flatnonzero(rows.training)
        fit=fit_eog_regression(grab(z["x"],train),grab(z["eog"],train))
        y=fit.apply(z["x"],z["eog"])
        ptp=np.ptp(contiguous_epochs(y,FS,5),axis=2).max(axis=1)*1e6
        np.testing.assert_allclose(ptp,rows.residual_max_ptp_uv,rtol=1e-10,atol=1e-9)
        ep=contiguous_epochs(y[z["target"]],FS,5)
        for policy in POLICIES:
            for budget in (4,6):
                if not all(ix[policy,budget,k] is not None for k in CONDITIONS):continue
                pick=ix[policy,budget,cond];r=rows.iloc[pick]
                starts=r.start_s.to_numpy()
                if len(pick)!=budget or not r[POLICIES[policy]].all():
                    raise ValueError("Unequal or rejected epoch selection")
                if policy=="buffer_outside_awake" and cond!="SED" and r.center.any():
                    raise ValueError("Strict awake selection overlaps center")
                groups[policy,budget,cond]=(ep[pick].copy(),starts)
                for rank,(_,x) in enumerate(r.iterrows(),1):
                    chosen.append(dict(subject=sub,policy=policy,epoch_budget=budget,condition=cond,
                        epoch_rank=rank,start_s=x.start_s,training_overlap=bool(x.training),
                        max_scalp_ptp_uv=x.residual_max_ptp_uv,guarded=bool(x.guarded),strict=bool(x.strict)))
                # Independent check of the reconstructed signal against the actual
                # published 5-s-window PSD broadband channel powers, not selection.
                f,p,_,_=epochwise_density(ep[pick],np.round(starts*FS).astype(int),FS,5.)
                q=band_rows(f,p)
                prior=psd_bands[(psd_bands.subject==sub)&(psd_bands.policy==policy)&(psd_bands.epoch_budget==budget)&
                                (psd_bands.condition==cond)&(psd_bands.window_s==5.)].set_index("channel")
                if len(prior)!=len(CHANNELS):raise ValueError("Missing PSD cross-check rows")
                for k,ch in enumerate(CHANNELS):
                    actual=q[k]["broadband"][0]*1e12;archived=prior.loc[ch,"broadband_uv2"]
                    np.testing.assert_allclose(actual,archived,rtol=1e-8,atol=1e-8)
                    psd_checks.append(dict(subject=sub,policy=policy,epoch_budget=budget,condition=cond,channel=ch,
                                          reconstructed_uv2=actual,published_uv2=archived,match=True))
        print(f"{sub} {cond}: reconstructed and checked against published spectral selection",flush=True)

    a_table=pd.DataFrame(chosen)
    keys=["policy","epoch_budget","condition","epoch_rank"]
    prev=psd_audit[psd_audit.subject==sub]
    pd.testing.assert_frame_equal(a_table.sort_values(keys).reset_index(drop=True),prev.sort_values(keys).reset_index(drop=True),
                                  check_dtype=False,check_exact=False,rtol=1e-8,atol=1e-8)
    a_table.to_csv(out/"selection_audit.csv",index=False)
    pd.DataFrame(psd_checks).to_csv(out/"psd_signal_parity.csv",index=False)

    return out,groups


def run_subject(a,sub,b,c,m,bq,bi,rq,ri,annotations,previous_qc,psd_audit,psd_bands):
    out,groups=reconstruct_frozen_groups(a,sub,b,c,m,bq,bi,rq,ri,annotations,previous_qc,psd_audit,psd_bands)
    entropy=[];edge_rows=[];epoch_rows=[]
    for k,ch in enumerate(CHANNELS):
        raw={key:v[0][:,k,:] for key,v in groups.items()}
        z={};raw_mean_sd={}
        for key,x in raw.items():
            z[key],mu,sd=standardize_epochs(x)
            raw_mean_sd[key]=(mu,sd)
        for mode,data in (("amplitude",raw),("standardized",z)):
            for bins in BINS:
                edges=shared_edges(list(data.values()),bins)
                edge_rows.append(dict(subject=sub,channel=ch,mode=mode,bins=bins,
                                  edge_low=edges[0],edge_high=edges[-1],bin_width=(edges[-1]-edges[0])/bins,
                                  edge_units="V" if mode=="amplitude" else "z"))
                for (policy,budget,cond),x in data.items():
                    h=epoch_shannon(x,edges)
                    if h.sample_count!=budget*N:raise ValueError("Incorrect sample count")
                    mu,sd=raw_mean_sd[policy,budget,cond]
                    meta=dict(subject=sub,policy=policy,epoch_budget=budget,condition=cond,channel=ch,mode=mode,bins=bins)
                    entropy.append(dict(**meta,pooled_bits=h.pooled_bits,mean_epoch_bits=h.mean_epoch_bits,
                                    heterogeneity_bits=h.heterogeneity_bits,occupied_bins=h.occupied_bins,
                                    sample_count=h.sample_count,mean_uv=mu*1e6,sd_uv=sd*1e6))
                    for j,bit in enumerate(h.epoch_bits):
                        epoch_rows.append(dict(**meta,epoch_rank=j+1,start_s=groups[policy,budget,cond][1][j],
                                               entropy_bits=bit))
    for name,table in (("channel_entropy",entropy),("histogram_edges",edge_rows),("epoch_entropy",epoch_rows)):
        pd.DataFrame(table).to_csv(out/f"{name}.csv",index=False)
    print(f"{sub}: Shannon recalculated for all frozen selections and sensitivities",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=Path("data/raw"))
    p.add_argument("--manifest",type=Path,default=Path("data/source_manifest.csv"))
    p.add_argument("--baseline",type=Path,default=Path("results/cohort_qc"))
    p.add_argument("--review",type=Path,default=Path("results/electrode_review"))
    p.add_argument("--context",type=Path,default=Path("results/awake_context"))
    p.add_argument("--psd",type=Path,default=Path("results/epochwise_psd"))
    p.add_argument("--annotations",type=Path,default=Path("docs/ARTIFACT_REVIEW_ANNOTATIONS.csv"))
    p.add_argument("--subjects",nargs="+")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    m=read(a.context,"epochwise_spectral_feasibility.csv",keep_default_na=False)
    eligible=m[(m.reference==LABEL)&(m.policy=="expanded")&(m.epoch_budget==4)&m.all_conditions_available].subject.tolist()
    subjects=a.subjects or eligible
    if len(set(subjects))!=len(subjects) or not set(subjects)<=set(eligible):
        p.error("Only frozen PSD cohort subjects may be recalculated")
    b=read(a.baseline,"subject_availability.csv",keep_default_na=False);c=read(a.review,"candidate_summary.csv",keep_default_na=False)
    bq=read(a.baseline,"condition_qc.csv");bi=read(a.baseline,"interval_sensitivity.csv")
    rq=read(a.review,"refit_condition_qc.csv");ri=read(a.review,"refit_interval_summary.csv")
    prev=read(a.context,"condition_qc.csv");psd_audit=read(a.psd,"selection_audit.csv");psd_bands=read(a.psd,"subject_channel_band_power.csv")
    ann=pd.read_csv(a.annotations,dtype={"subject":str},keep_default_na=False)
    annotations={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in ann.itertuples()}
    failed=False
    for sub in subjects:
        try:run_subject(a,sub,b,c,m,bq,bi,rq,ri,annotations,prev,psd_audit,psd_bands)
        except Exception as e:
            print(f"{sub}: ERROR {type(e).__name__}: {e}",flush=True)
            failed=True
    return int(failed)

if __name__=="__main__":raise SystemExit(main())
