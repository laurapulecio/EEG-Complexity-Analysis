"""Finite-scale diagnostics; reuse exact spectral-pilot matched windows.
Run from repository root after the ICA/OLS and pre-ICA pilot outputs exist.
All individual traces, profiles and surrogate draws are local-only outputs.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from spectral_wavelet_pilot import load_subject, FS, DURATION, COLORS
from eegstudy.config import BANDS, CHANNELS, CONDITIONS
from eegstudy.metrics import legacy_rs
from eegstudy.scaling import (scale_grid, scaling_profile, log_fit, higuchi_lengths, higuchi_fit,
                              band_and_envelope, fractional_gaussian_noise, phase_randomized)

RANGES={"short_064_240ms":(.064,.24),"mid_250ms_1s":(.25,1.),"upper_500ms_2s":(.5,2.)}
GRID={k:scale_grid(FS,*v) for k,v in RANGES.items()}
SCALES=np.unique(np.concatenate(list(GRID.values())))
KMAX=(8,16,32,64)
CALIBRATION_TRIALS=24
SURROGATE_TRIALS=24
SEED=20261222
TRIM=4
PRIMARY="upper_500ms_2s"
BAND_ORDER=list(BANDS)
METHOD_ORDER=["filter_only","recorded_average","revised_ols","ica"]


def core(x,seconds=TRIM):
    m=int(FS*seconds)
    return x[m:-m] if m else x


def rows_for(x,meta,*,full=True,profile=None):
    scales=SCALES if full else GRID[PRIMARY]
    rs,df,n,v=scaling_profile(x,scales)
    fits=[]
    for name in (RANGES if full else [PRIMARY]):
        g=GRID[name];ix=np.searchsorted(scales,g)
        for metric,values,blocks in (("rs",rs,v),("dfa1",df,n)):
            f=log_fit(g,values[ix])
            fits.append(dict(**meta,metric=metric,fit_range=name,value=f.slope,r2=f.r2,
                             scale_min_samples=f.low,scale_max_samples=f.high,n_scales=f.n,
                             min_complete_blocks=int(blocks[ix].min()),duration_s=len(x)/FS))
    if meta["representation"]!="envelope":
        km=max(KMAX) if full else 16
        k,l=higuchi_lengths(x,km)
        for cap in (KMAX if full else [16]):
            f=higuchi_fit(k[:cap],l[:cap])
            fits.append(dict(**meta,metric="higuchi_fd",fit_range=f"kmax_{cap}",value=f.slope,r2=f.r2,
                             scale_min_samples=f.low,scale_max_samples=f.high,n_scales=f.n,
                             min_complete_blocks=None,duration_s=len(x)/FS))
    if full and meta["representation"]!="envelope":
        fits.append(dict(**meta,metric="legacy_rs",fit_range="one_scale",value=legacy_rs(x),r2=None,
                         scale_min_samples=len(x),scale_max_samples=len(x),n_scales=1,
                         min_complete_blocks=1,duration_s=len(x)/FS))
    if profile is not None:
        for s,a,b,c,d in zip(scales,rs,df,n,v):
            profile.append(dict(**meta,scale_samples=int(s),scale_s=s/FS,rs=float(a),
                                dfa1_fluctuation_uv=float(b*1e6),complete_blocks=int(c),valid_rs_blocks=int(d)))
    return fits


def features(x,meta,*,full=True,profile=None,extra_windows=False):
    """Filter within guarded excerpt, then common core; no flagged outside samples."""
    ret=[]
    broad_windows={"full20":x,"core12":core(x)}
    if extra_windows:
        broad_windows.update(core10=core(x,5),first10=x[:2500],last10=x[2500:])
    for window,z in broad_windows.items():
        ret+=rows_for(z,dict(**meta,representation="broadband",band="broadband",window=window),
                      full=full,profile=profile)
    for band,(lo,hi) in BANDS.items():
        b,e=band_and_envelope(x,FS,lo,hi)
        for representation,z in (("waveform",b),("envelope",e)):
            ret+=rows_for(core(z),dict(**meta,representation=representation,band=band,window="core12"),
                          full=full,profile=profile)
            if extra_windows:
                ret+=rows_for(core(z,5),dict(**meta,representation=representation,band=band,window="core10"),
                              full=full,profile=profile)
    return ret


def stable_rng(*parts):
    token="|".join(map(str,(SEED,)+parts)).encode()
    return np.random.default_rng(int.from_bytes(hashlib.sha256(token).digest()[:8],"little"))


def calibration():
    result=[]
    for trial in range(CALIBRATION_TRIALS):
        for h in (.3,.5,.7):
            x=fractional_gaussian_noise(5000,h,stable_rng("fgn",trial,h))
            for kind,y in (("fgn",x),("fbm",np.cumsum(x))):
                meta=dict(kind=kind,h=h,trial=trial,representation="broadband",band="broadband",window="full20")
                result+=rows_for(y,meta)
        # 60 s synthetic context, FIR low cutoff approximately mimics pilot bandwidth
        # (not the exact MNE preprocessing), center 20 s, then same local feature FIR.
        white=stable_rng("white",trial).normal(size=15000)
        filtered,_=band_and_envelope(white,FS,.1,30)
        for kind,z in (("white",white[5000:10000]),("broadband_filtered_white",filtered[5000:10000])):
            result+=features(z,dict(kind=kind,h=.5,trial=trial),full=True)
    return pd.DataFrame(result)


def save_summary_figures(cal,observed,surrogate,out):
    p=cal[(cal.fit_range==PRIMARY)&(cal.window=="full20")&cal.kind.isin(["fgn","fbm"])]
    q=cal[(cal.metric=="higuchi_fd")&(cal.fit_range=="kmax_16")&(cal.window=="full20")&(cal.kind=="fbm")]
    fig,axs=plt.subplots(1,3,figsize=(12,4),layout="constrained")
    for a,kind,metric in ((axs[0],"fgn","rs"),(axs[1],"fgn","dfa1"),(axs[2],"fbm","higuchi_fd")):
        dat=q if metric=="higuchi_fd" else p[(p.kind==kind)&(p.metric==metric)]
        h=np.array([.3,.5,.7]);g=[dat[dat.h==j].value for j in h]
        a.boxplot(g,positions=h,widths=.08,showfliers=True)
        expected=2-h if metric=="higuchi_fd" else h
        a.plot(h,expected,"o--",color="#b24c31",label="Theoretical target")
        a.set(xticks=h,xlabel="Simulated H",ylabel="Estimated slope / dimension",
              title={"rs":"fGn: multiscale R/S","dfa1":"fGn: DFA1","higuchi_fd":"fBm: Higuchi dimension"}[metric])
        a.grid(alpha=.18);a.legend(frameon=False,fontsize=8)
    fig.suptitle("Synthetic calibration • 24 draws per H, 20 s at 250 Hz\nFinite-window slope ranges 0.5–2 s (R/S, DFA); Higuchi k ≤ 16")
    fig.savefig(out/"synthetic_calibration.png",dpi=150);plt.close(fig)

    # Primary revised-OLS estimates and phase surrogate medians: separate subjects, no inference.
    obs=observed[(observed.method=="revised_ols")&(observed.metric=="dfa1")&(observed.fit_range==PRIMARY)&(observed.window=="core12")]
    sun=surrogate[(surrogate.metric=="dfa1")&(surrogate.fit_range==PRIMARY)&(surrogate.window=="core12")&(surrogate.surrogate=="phase")]
    ctrl=cal[(cal.kind=="broadband_filtered_white")&(cal.metric=="dfa1")&(cal.fit_range==PRIMARY)&(cal.window=="core12")]
    subjects=sorted(obs.subject.unique())
    fig,axs=plt.subplots(len(subjects),2,figsize=(12,3.8*len(subjects)),layout="constrained",sharey=True,squeeze=False)
    for i,s in enumerate(subjects):
        for j,representation in enumerate(("waveform","envelope")):
            a=axs[i,j]
            for k,c in enumerate(CONDITIONS):
                t=obs[(obs.subject==s)&(obs.condition==c)&(obs.representation==representation)]
                u=sun[(sun.subject==s)&(sun.condition==c)&(sun.representation==representation)]
                xx=np.arange(4)+(k-1)*.22
                vals=[t[t.band==b].value.mean() for b in BAND_ORDER]
                med=[u[u.band==b].median_value.mean() for b in BAND_ORDER]
                a.plot(xx,vals,"o-",color=COLORS[c],label=c,lw=1.4)
                a.plot(xx,med,"x--",color=COLORS[c],alpha=.75,lw=1.1)
            ctr=ctrl[ctrl.representation==representation]
            a.plot(np.arange(4),[ctr[ctr.band==b].value.median() for b in BAND_ORDER],"D:",color="#444444",label="Filtered white noise",ms=4)
            a.set(xticks=range(4),xticklabels=BAND_ORDER,title=f"{s} | {representation}",ylabel="DFA1 slope, 0.5–2 s")
            a.grid(alpha=.2);a.axhline(.5,color="#999999",lw=.8)
            a.legend(frameon=False,fontsize=8,ncol=2)
    fig.suptitle("Matched 12 s core • five-channel mean per participant\nCircles: observed; crosses: phase-surrogate medians; no long-memory inference")
    fig.savefig(out/"band_scaling_controls.png",dpi=150);plt.close(fig)

    ob=observed[(observed.method=="revised_ols")&(observed.representation=="broadband")&(observed.window=="full20")]
    fig,axs=plt.subplots(len(subjects),3,figsize=(13,3.5*len(subjects)),layout="constrained",squeeze=False)
    for i,s in enumerate(subjects):
        for j,metric in enumerate(("rs","dfa1","higuchi_fd")):
            a=axs[i,j]
            keys=list(RANGES) if metric!="higuchi_fd" else [f"kmax_{k}" for k in KMAX]
            labels=["64–240 ms","0.25–1 s","0.5–2 s"] if metric!="higuchi_fd" else [str(k) for k in KMAX]
            for c in CONDITIONS:
                t=ob[(ob.subject==s)&(ob.condition==c)&(ob.metric==metric)]
                a.plot(range(len(keys)),[t[t.fit_range==k].value.mean() for k in keys],"o-",color=COLORS[c],label=c)
            a.set(xticks=range(len(keys)),xticklabels=labels,title=f"{s} | {metric}",ylabel="Slope / dimension",xlabel="Fit range" if metric!="higuchi_fd" else "kmax (samples)")
            a.grid(alpha=.2);a.legend(frameon=False,fontsize=8)
    fig.suptitle("Broadband finite-scale sensitivity • identical matched 20 s excerpts\nRevised OLS; five-channel mean per participant")
    fig.savefig(out/"broadband_scale_sensitivity.png",dpi=150);plt.close(fig)


def run(args):
    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    cal=calibration();cal.to_csv(out/"synthetic_trials.csv",index=False)
    print("synthetic calibration complete",flush=True)
    observed=[];profiles=[];surrogates=[];availability=[]
    for subject in args.subjects:
        start,by,starts,excluded=load_subject(subject,args.pre_root,args.ols_root,args.ica_root)
        if by is None:
            availability.append(dict(subject=subject,method="revised_ols",available=False,status="no guarded matched 20 s"))
            continue
        for method,signals in by.items():
            availability.append(dict(subject=subject,method=method,available=True,
                               status="guarded candidate" if method in ("revised_ols","ica") else "unguarded sensitivity",start_s=start,duration_s=DURATION))
            for c,a in signals.items():
                for i,ch in enumerate(CHANNELS):
                    x=a[i]
                    meta=dict(subject=subject,condition=c,method=method,channel=ch,relative_start_s=start)
                    observed+=features(x,meta,full=True,profile=profiles,extra_windows=True)
                    if method=="revised_ols":
                        for kind in ("phase","shuffle"):
                            rng=stable_rng(subject,c,ch,kind)
                            reps=[]
                            for trial in range(SURROGATE_TRIALS):
                                y=phase_randomized(x,rng) if kind=="phase" else rng.permutation(x)
                                reps+=features(y,dict(**meta,surrogate=kind,trial=trial),full=False)
                            surrogates+=reps
            print(f"{subject} {method} scaling complete",flush=True)
    pd.DataFrame(availability).to_csv(out/"availability.csv",index=False)
    if not observed:
        raise ValueError("No guarded matched 20 s candidates; see availability.csv")
    obs=pd.DataFrame(observed);prof=pd.DataFrame(profiles);sur=pd.DataFrame(surrogates)
    obs.to_csv(out/"observed_features.csv",index=False);prof.to_csv(out/"scaling_profiles.csv",index=False);sur.to_csv(out/"surrogate_trials.csv",index=False)
    group=["subject","condition","method","channel","relative_start_s","surrogate","representation","band","window","metric","fit_range"]
    su=sur.groupby(group,as_index=False).value.agg(median_value="median",p10=lambda x:x.quantile(.1),p90=lambda x:x.quantile(.9))
    su.to_csv(out/"surrogate_channel_summary.csv",index=False)
    group2=["subject","condition","method","representation","band","window","metric","fit_range"]
    agg=obs.groupby(group2,as_index=False).agg(value=("value","mean"),mean_r2=("r2","mean"),channels=("channel","nunique"))
    agg.to_csv(out/"observed_summary.csv",index=False)
    sum_su=su.groupby(group2+["surrogate"],as_index=False)[["median_value","p10","p90"]].mean()
    sum_su.to_csv(out/"surrogate_summary.csv",index=False)
    cg=["kind","h","representation","band","window","metric","fit_range"]
    cal.groupby(cg,as_index=False).value.agg(median="median",p10=lambda x:x.quantile(.1),p90=lambda x:x.quantile(.9)).to_csv(out/"synthetic_summary.csv",index=False)
    save_summary_figures(cal,obs,su,out)
    (out/"run.json").write_text(json.dumps(dict(status="finite-scale exploratory diagnostics; no H/LRTC inference",fs=FS,duration_s=DURATION,
       core_trim_s=TRIM,extra_trim_s=5,scale_ranges=RANGES,scale_samples={k:v.tolist() for k,v in GRID.items()},minimum_blocks=5,
       higuchi_kmax=KMAX,calibration_trials=CALIBRATION_TRIALS,surrogate_trials_per_type=SURROGATE_TRIALS,seed=SEED,
       fir="centered Hamming FIR order 2*ceil(fs/low); nominal half-amplitude cutoffs; FFT Hilbert envelope; trim",
       surrogate="random phase preserving full-window DFT magnitude; shuffle; both before feature FIR and core trim",
       source="same spectral-wavelet pilot interval, OLS primary; variants unguarded except coincident ICA"),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pre-root",required=True,type=Path);p.add_argument("--ols-root",required=True,type=Path)
    p.add_argument("--ica-root",required=True,type=Path);p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",required=True,type=Path)
    run(p.parse_args())
