"""Frozen PSD-matched separate 5 s DWT and CWT transforms; no raw exports."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.epochwise_wavelets import dwt_epoch, cwt_epoch
from recalculate_epochwise_psd import LABEL, read
from recalculate_epochwise_shannon import reconstruct_frozen_groups

LEVELS=(5,6)


def wavelet_subject(a,sub,b,c,m,bq,bi,rq,ri,annotations,prev,psd_audit,psd_bands):
    out,groups=reconstruct_frozen_groups(a,sub,b,c,m,bq,bi,rq,ri,annotations,prev,psd_audit,psd_bands)
    # Every distinct epoch/channel is transformed only once. Overlapping
    # policy/budget datasets use the same cached feature, never joined signals.
    cache={};errors=[];f=None;scales=None
    for (policy,budget,cond),(x,starts) in groups.items():
        for j,start in enumerate(starts):
            for k,ch in enumerate(CHANNELS):
                key=(cond,float(start),ch)
                if key in cache:continue
                trace=x[j,k]
                d={}
                for level in LEVELS:
                    d[level],err=dwt_epoch(trace,level=level)
                    errors.append(dict(subject=sub,condition=cond,start_s=start,channel=ch,level=level,reconstruction_error_uv=err*1e6))
                f0,s0,w=cwt_epoch(trace)
                if f is None:f=f0;scales=s0
                np.testing.assert_array_equal(f,f0)
                np.testing.assert_array_equal(scales,s0)
                cache[key]=(d,w)
    drows=[];crows=[];maps={};support=[]
    first=next(iter(cache.values()))[1]
    for k,row in first.items():
        for j,frequency in enumerate(f):
            support.append(dict(envelope_k=k,frequency_hz=frequency,scale=scales[j],core_samples=row["core_samples"][j],
                                core_cycles=row["core_cycles"][j],supported=bool(row["supported"][j]),
                                full_time_bins=int(np.isfinite(row["time_mean"][j]).sum())))
    for (policy,budget,cond),(x,starts) in groups.items():
        for ch in CHANNELS:
            entries=[cache[cond,float(start),ch] for start in starts]
            meta=dict(subject=sub,policy=policy,epoch_budget=budget,condition=cond,channel=ch)
            for level in LEVELS:
                for component,model in entries[0][0][level].items():
                    models=[d[level][component] for d,w in entries]
                    drows.append(dict(**meta,level=level,component=component,low_hz=model.low_hz,high_hz=model.high_hz,
                                      core_samples=model.core_samples,full_rms_uv=np.sqrt(np.mean([r.full_ms for r in models]))*1e6,
                                      core_rms_uv=np.sqrt(np.mean([r.core_ms for r in models]))*1e6))
            for envelope_k in (2,3):
                mean=np.mean([w[envelope_k]["mean"] for d,w in entries],axis=0)*1e12
                for j,frequency in enumerate(f):
                    crows.append(dict(**meta,envelope_k=envelope_k,frequency_hz=frequency,
                                      intensity_uv2=mean[j],supported=bool(np.isfinite(mean[j]))))
        # Local-only channel/epoch mean time-frequency illustration, no individual
        # scalogram or raw coefficients exported to Git. Only 4-epoch display.
        if budget==4:
            wmat=np.mean([cache[cond,float(start),ch][1][3]["time_mean"] for start in starts for ch in CHANNELS],axis=0)*1e12
            maps[f"{policy}__{cond}"]=wmat
    np.savez_compressed(out/"aggregate_time_frequency.npz",frequency_hz=f,time_s=np.arange(50)*.1+.05,**maps)
    for name,rows in (("channel_dwt",drows),("channel_cwt",crows),("frequency_support",support),("dwt_reconstruction",errors)):
        pd.DataFrame(rows).to_csv(out/f"{name}.csv",index=False)
    print(f"{sub}: {len(cache)} distinct electrode-epochs transformed and reconstruction verified",flush=True)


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
    if len(set(subjects))!=len(subjects) or not set(subjects)<=set(eligible):p.error("Use frozen eligible cohort only")
    b=read(a.baseline,"subject_availability.csv",keep_default_na=False);c=read(a.review,"candidate_summary.csv",keep_default_na=False)
    bq=read(a.baseline,"condition_qc.csv");bi=read(a.baseline,"interval_sensitivity.csv")
    rq=read(a.review,"refit_condition_qc.csv");ri=read(a.review,"refit_interval_summary.csv")
    prev=read(a.context,"condition_qc.csv");psd_audit=read(a.psd,"selection_audit.csv");psd_bands=read(a.psd,"subject_channel_band_power.csv")
    ann=pd.read_csv(a.annotations,dtype={"subject":str},keep_default_na=False)
    annotations={(r.subject,r.condition,int(r.epoch)):dict(decision=r.decision,reason=r.reason) for r in ann.itertuples()}
    failed=False
    for sub in subjects:
        try:wavelet_subject(a,sub,b,c,m,bq,bi,rq,ri,annotations,prev,psd_audit,psd_bands)
        except Exception as e:
            print(f"{sub}: ERROR {type(e).__name__}: {e}",flush=True);failed=True
    return int(failed)

if __name__=="__main__":raise SystemExit(main())
