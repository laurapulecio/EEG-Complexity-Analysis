"""Regenerate PSD, DWT and CWT from matched guarded 20 s pilot windows.

Only OLS-guarded windows define the compared time interval; filter-only and
average-reference are explicitly unguarded preprocessing sensitivity variants.
ICA is included only when it has its own guard on the identical interval.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from eegstudy.config import CHANNELS,CONDITIONS,BANDS
from eegstudy.reference import recorded_average_reference
from eegstudy.time_frequency import welch_density,spectral_band_powers,dyadic_reconstructions,dwt_core_margin,morlet_intensity

FS=250.;DURATION=20;N=int(FS*DURATION)
COLORS={"EO":"#1b77a8","EC":"#23866d","SED":"#ca6e35"}
METHOD_COLORS={"filter_only":"#858585","recorded_average":"#7758aa","revised_ols":"#117c85","ica":"#c57d1a"}
METHODS=("filter_only","recorded_average","revised_ols","ica")
BAND_ORDER=("delta","theta","alpha","gap_12_13","beta")
BAND_COLORS=("#3675a9","#77a9ca","#389383","#bfc2c5","#cf8844")
WINDOWS=(("full20",0,20,2.),("full20",0,20,4.),("full20",0,20,5.),
         ("first10",0,10,4.),("last10",10,20,4.))

def write(path,rows):
    if not rows:raise ValueError(f"No rows for {path}")
    with Path(path).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def guarded_start(p):
    f=p/"matched_windows.csv";npz=p/"guarded_candidate_20s.npz"
    if not f.exists():raise ValueError(f"Missing window manifest {f}")
    m=pd.read_csv(f)
    a=m[(m.policy=="guarded_ok")&(m.duration_s==DURATION)]
    if len(a)!=1:raise ValueError(f"Ambiguous 20 s manifest {p}")
    row=a.iloc[0]
    if not bool(row.available):
        if npz.exists():raise ValueError("Window file exists despite unavailable manifest")
        return None
    s=int(row.start_relative_s)
    if row.end_relative_s-s!=DURATION or not npz.exists():raise ValueError("Invalid guard manifest")
    return s

def read_candidate(p):
    with np.load(p/"guarded_candidate_20s.npz",allow_pickle=False) as f:
        if list(f["channels"])!=list(CHANNELS):raise ValueError("Wrong channel order")
        out={c:f[c] for c in CONDITIONS}
    for a in out.values():
        if a.shape!=(len(CHANNELS),N) or not np.isfinite(a).all():raise ValueError("Invalid candidate shape or data")
    return out

def load_subject(sub,pre_root,ols_root,ica_root):
    ols=ols_root/f"sub-{sub}";ica=ica_root/f"sub-{sub}";pre=pre_root/f"sub-{sub}"
    start=guarded_start(ols)
    if start is None:return None,None,None,None
    m=json.loads((ols/"run.json").read_text());source=json.loads((pre/"run.json").read_text())
    if source["sampling_hz"]!=FS or source["segment_duration_s"]!=60 or m["subject"]!=sub:raise ValueError("Unexpected source metadata")
    i,j=int(FS*start),int(FS*(start+DURATION))
    by={"filter_only":{},"recorded_average":{},"revised_ols":read_candidate(ols)}
    with np.load(pre/"pre_ica.npz",allow_pickle=False) as f:
        names=list(map(str,f["channels"]));use=np.array([c not in m["excluded_scalp"] for c in names])
        if not use.sum()>=len(CHANNELS) or set(CHANNELS)&set(m["excluded_scalp"]):raise ValueError("Excluded target")
        target=[names.index(c) for c in CHANNELS]
        for c in CONDITIONS:
            x=f[f"eeg_{c}"]
            if x.shape!=(len(names),int(FS*60)):raise ValueError("Wrong pre-ICA shape")
            by["filter_only"][c]=x[target,i:j]
            by["recorded_average"][c]=recorded_average_reference(x,use)[target,i:j]
    ica_start=guarded_start(ica)
    if ica_start==start:
        im=json.loads((ica/"run.json").read_text())
        if sorted(im["excluded_scalp"])!=sorted(m["excluded_scalp"]):raise ValueError("ICA and OLS reference sets differ")
        by["ica"]=read_candidate(ica)
    return start,by,source["segment_starts_s"],m["excluded_scalp"]

def plot_scalograms(sub,plots,out):
    fig,axs=plt.subplots(2,3,figsize=(12,7),sharex=True,sharey=True,layout="constrained")
    finite=np.concatenate([v[1][v[2][3]] for v in plots.values()])
    vmin,vmax=np.percentile(finite[finite>0],[5,99])
    norm=LogNorm(max(vmin,1e-12),max(vmax,vmin*1.001),clip=True)
    t=np.arange(N)/FS
    for i,ch in enumerate(("C4","P4")):
        for j,c in enumerate(CONDITIONS):
            f,p,m=plots[(ch,c)];a=axs[i,j]
            z=np.ma.masked_where(~m[3],p)
            im=a.pcolormesh(t[::5],f,z[:,::5],shading="auto",cmap="magma",norm=norm,rasterized=True)
            a.set_yscale("log");a.set_yticks([.5,1,2,4,8,12,20,30],labels=["0.5","1","2","4","8","12","20","30"])
            a.set_facecolor("#e3e5e7");a.set_title(f"{ch} — {c}")
            if j==0:a.set_ylabel("Frequency (Hz)")
            if i==1:a.set_xlabel("Time within matched window (s)")
    fig.colorbar(im,ax=axs,shrink=.8,label="Scale-normalized CWT intensity (µV², not PSD)")
    fig.suptitle(f"Subject {sub} · revised OLS · Morlet CWT\nGray: conservative edge mask; color limits shared (5th–99th percentile)")
    fig.savefig(out/f"sub-{sub}_scalograms_C4_P4.png",dpi=150);plt.close(fig)

def plot_dwt_traces(sub,plots,ch,out):
    levels=["Original","A8"]+[f"D{j}" for j in range(8,0,-1)]
    fig,axs=plt.subplots(len(levels),3,figsize=(11,14),sharex=True,layout="constrained")
    t=np.arange(N)/FS;edge=dwt_core_margin()/FS
    for i,k in enumerate(levels):
        max_y=max(np.max(np.abs(plots[(ch,c)][k][2])) for c in CONDITIONS)*1e6
        lim=max(1.08*max_y,1e-6)
        for j,c in enumerate(CONDITIONS):
            lo,hi,x=plots[(ch,c)][k];a=axs[i,j]
            a.plot(t,x*1e6,color=COLORS[c],lw=.65)
            a.axvspan(0,edge,color="#e6e6e6",alpha=.6);a.axvspan(DURATION-edge,DURATION,color="#e6e6e6",alpha=.6)
            a.set_ylim(-lim,lim);a.set_xlim(0,DURATION)
            if i==0:a.set_title(c)
            if j==0:a.set_ylabel(f"{k}\n{lo:.2f}–{hi:.2f} Hz" if k!="Original" else "Original\nµV",fontsize=8)
            if i==len(levels)-1:a.set_xlabel("Time (s)")
    fig.suptitle(f"Subject {sub} — {ch} · revised OLS · db2 components\nNominal dyadic intervals (not exact EEG bands); gray: trimmed core margins")
    fig.savefig(out/f"sub-{sub}_dwt_{ch}.png",dpi=135);plt.close(fig)

def summary_plots(psd,band,dwt,cwt,out):
    # Every curve is the mean over five target electrodes in one subject, not a cohort average.
    subjects=sorted(band.subject.unique());b=band.query("method=='revised_ols' and window=='full20' and welch_seconds==4")
    fig,axs=plt.subplots(len(subjects),2,figsize=(11,3.6*len(subjects)),squeeze=False,layout="constrained")
    for i,s in enumerate(subjects):
        a,h=axs[i]
        for c in CONDITIONS:
            p=psd[(psd.subject==s)&(psd.condition==c)&(psd.method=="revised_ols")&(psd.window=="full20")&(psd.welch_seconds==4)]
            g=p.groupby("frequency_hz").psd_uv2_hz.mean()
            a.semilogy(g.index,g.values,color=COLORS[c],label=c,lw=1.7)
        a.set(xlim=(.5,30),xlabel="Frequency (Hz)",ylabel="Mean PSD (µV²/Hz)",title=f"{s} | Welch, 4 s")
        a.grid(alpha=.22);a.legend(frameon=False,loc="upper right")
        bottom=np.zeros(3)
        for k,col in zip(BAND_ORDER,BAND_COLORS):
            vals=np.array([b[(b.subject==s)&(b.condition==c)&(b.band==k)].relative_percent.mean() for c in CONDITIONS])
            h.bar(list(CONDITIONS),vals,bottom=bottom,color=col,label=k.replace("gap_12_13","12–13 Hz"),width=.65)
            bottom+=vals
        h.set(ylim=(0,100),ylabel="Mean relative band power (%)",title="Relative power, 0.5–30 Hz")
        h.legend(fontsize=8,frameon=False,ncol=3,loc="upper center",bbox_to_anchor=(.5,-.10))
    fig.suptitle("Matched guarded 20 s excerpts — revised ocular regression\nDescriptive within-participant means of five channels")
    fig.savefig(out/"psd_ols_summary.png",dpi=160);plt.close(fig)
    for s in subjects:
        fig,axs=plt.subplots(1,3,figsize=(12,3.5),sharey=True,layout="constrained")
        for j,c in enumerate(CONDITIONS):
            a=axs[j]
            for method in METHODS:
                p=psd[(psd.subject==s)&(psd.condition==c)&(psd.method==method)&(psd.window=="full20")&(psd.welch_seconds==4)]
                if p.empty:continue
                g=p.groupby("frequency_hz").psd_uv2_hz.mean();a.semilogy(g.index,g.values,color=METHOD_COLORS[method],label=method.replace("_"," "),lw=1.5)
            a.set(xlim=(.5,30),xlabel="Frequency (Hz)",title=c);a.grid(alpha=.2)
            if j==0:a.set_ylabel("Mean PSD (µV²/Hz)")
            if j==2:a.legend(fontsize=8,frameon=False)
        fig.suptitle(f"Subject {s} · identical 20 s windows · preprocessing sensitivity\nFilter-only and average are comparison signals, not guarded-clean data")
        fig.savefig(out/f"sub-{s}_psd_correction.png",dpi=150);plt.close(fig)
    fig,axs=plt.subplots(len(subjects),2,figsize=(11,3.7*len(subjects)),squeeze=False,layout="constrained")
    for i,s in enumerate(subjects):
        a,h=axs[i]
        for c in CONDITIONS:
            p=cwt[(cwt.subject==s)&(cwt.condition==c)&(cwt.method=="revised_ols")]
            g=p.groupby("frequency_hz").mean_intensity_core3_uv2.mean()
            a.loglog(g.index,g.values,color=COLORS[c],label=c,lw=1.7)
            q=dwt[(dwt.subject==s)&(dwt.condition==c)&(dwt.method=="revised_ols")]
            keys=["A8"]+[f"D{j}" for j in range(8,0,-1)]
            vals=[q[q.component==k].rms_core_uv.mean() for k in keys]
            h.semilogy(keys,vals,marker="o",ms=3,color=COLORS[c],label=c,lw=1.5)
        a.set(title=f"{s} | Morlet, edge-masked global spectrum",xlabel="Frequency (Hz)",ylabel="Mean |W|²/scale (µV²)")
        a.set_xticks([.5,1,2,4,8,16,30],labels=["0.5","1","2","4","8","16","30"]);a.grid(alpha=.2);a.legend(frameon=False)
        h.set(title="db2, reconstructed core RMS",xlabel="Nominal dyadic component (not EEG bands)",ylabel="Mean RMS (µV)");h.grid(alpha=.2)
        h.legend(frameon=False)
    fig.suptitle("Wavelet summaries — same matched excerpts\nCWT intensity is not PSD; DWT component RMS is not additive power")
    fig.savefig(out/"wavelet_ols_summary.png",dpi=160);plt.close(fig)

def run(pre_root,ols_root,ica_root,subjects,out):
    if out.exists():raise ValueError("Use fresh output directory")
    out.mkdir(parents=True)
    status=[];psd=[];band=[];dwt=[];cwt=[];checks=[]
    for sub in subjects:
        start,by,starts,removed=load_subject(sub,pre_root,ols_root,ica_root)
        if by is None:
            status.append(dict(subject=sub,method="revised_ols",status="no guarded matched 20s",relative_start_s=None,duration_s=None,excluded_scalp=None))
            continue
        scalo={};dplots={}
        for method,signals in by.items():
            status.append(dict(subject=sub,method=method,status="matched same excerpt; guarded candidate" if method in ("revised_ols","ica") else "matched same excerpt; unguarded sensitivity",relative_start_s=start,duration_s=DURATION,excluded_scalp=";".join(removed) if method!="filter_only" else "not rereferenced"))
            for c,a in signals.items():
                for i,ch in enumerate(CHANNELS):
                    x=a[i];base=dict(subject=sub,condition=c,channel=ch,method=method,
                         relative_start_s=start,absolute_start_s=starts[c]+start,duration_s=DURATION)
                    for label,l,r,seconds in WINDOWS:
                        y=x[int(l*FS):int(r*FS)]
                        f,p,nseg=welch_density(y,FS,seconds)
                        params=dict(window=label,welch_seconds=seconds,n_welch_segments=nseg,bin_hz=float(f[1]-f[0]))
                        for hz,v in zip(f[(f>=.5)&(f<=30)],p[(f>=.5)&(f<=30)]):
                            psd.append(dict(**base,**params,frequency_hz=float(hz),psd_uv2_hz=float(v*1e12)))
                        for k,(power,rel) in spectral_band_powers(f,p).items():
                            band.append(dict(**base,**params,band=k,power_uv2=power*1e12,relative_percent=rel*100))
                    d=dyadic_reconstructions(x,FS,level=8)
                    margin=dwt_core_margin()
                    residual=float(np.max(np.abs(sum(v[2] for v in d.values())-x))*1e6)
                    if residual>1e-6:raise ValueError("DWT reconstruction error")
                    checks.append(dict(**base,max_dwt_reconstruction_error_uv=residual,dwt_core_samples=len(x)-2*margin))
                    for k,(lo,hi,v) in d.items():
                        dwt.append(dict(**base,component=k,nominal_low_hz=lo,nominal_high_hz=hi,
                            rms_full_uv=float(np.sqrt(np.mean(v**2))*1e6),rms_core_uv=float(np.sqrt(np.mean(v[margin:-margin]**2))*1e6),
                            margin_each_side_s=margin/FS))
                    f,s,p,m=morlet_intensity(x,FS)
                    for z,hz in enumerate(f):
                        if not m[3][z].any():raise ValueError("No CWT edge-safe samples; report unavailable")
                        cwt.append(dict(**base,frequency_hz=float(hz),scale=float(s[z]),
                            mean_intensity_core2_uv2=float(p[z,m[2][z]].mean()*1e12),
                            mean_intensity_core3_uv2=float(p[z,m[3][z]].mean()*1e12),
                            valid_fraction_core2=float(m[2][z].mean()),valid_fraction_core3=float(m[3][z].mean())))
                    if method=="revised_ols" and ch in ("C4","P4"):
                        scalo[(ch,c)]=(f,p*1e12,m);dplots[(ch,c)]={"Original":(0,30,x),**d}
            print(f"{sub} {method}: PSD, DWT, CWT complete",flush=True)
        plot_scalograms(sub,scalo,out)
        for ch in ("C4","P4"):plot_dwt_traces(sub,dplots,ch,out)
    write(out/"availability.csv",status)
    if not band:return
    for name,rows in (("psd_density",psd),("band_power",band),("dwt_components",dwt),("cwt_global",cwt),("reconstruction_checks",checks)):
        write(out/(name+".csv"),rows)
    p,b,d,g=map(pd.DataFrame,(psd,band,dwt,cwt))
    b.groupby(["subject","condition","method","window","welch_seconds","band"],as_index=False)[["power_uv2","relative_percent"]].mean().to_csv(out/"band_summary.csv",index=False)
    summary_plots(p,b,d,g,out)
    (out/"run.json").write_text(json.dumps(dict(status="exploratory matched 20 s windows, no cohort inference",
         sampling_hz=FS,welch_windows=WINDOWS,bands=BANDS,gap_hz=[12,13],broadband_hz=[.5,30],
         cwt=dict(wavelet="cmor1.5-1.0",frequencies_hz=[.5,30],n=64,edge_multipliers=[2,3],power="|W|²/scale, not PSD"),
         dwt=dict(wavelet="db2",level=8,mode="symmetric",margin_samples=dwt_core_margin(),rms="not additive powers"),
         selection="revised OLS guarded 20 s fixed interval; comparison variants same samples; ICA only if same guarded interval"),indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pre-root",required=True,type=Path);p.add_argument("--ols-root",required=True,type=Path);p.add_argument("--ica-root",required=True,type=Path)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    run(a.pre_root,a.ols_root,a.ica_root,a.subjects,a.out)
