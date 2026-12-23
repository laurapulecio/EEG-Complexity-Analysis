"""Verify and summarize frozen, independently transformed epochs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from summarize_epochwise_psd import read_all, qstats

BASE=["subject","policy","epoch_budget","condition"]
POLICIES=("expanded","buffer_outside_awake")
COLORS={"EO":"#1876a3","EC":"#25846f","SED":"#be673d"}
ANCHORS=(2.,6.,10.,20.)
CONTRASTS=(("EO","EC"),("EO","SED"),("EC","SED"))
DKEY=["level","component","low_hz","high_hz","core_samples"]
CKEY=["envelope_k","frequency_hz","supported"]


def matched(t):
    keys=["subject","epoch_budget"]
    e=t[t.policy=="expanded"].merge(t[t.policy==POLICIES[1]][keys].drop_duplicates(),on=keys)
    e["policy"]="expanded_matched_strict"
    return pd.concat([t,e],ignore_index=True)


def summaries(t,keys,cols,log_ratio=False):
    condition=[];paired=[]
    groups=["policy","epoch_budget"]+keys
    for ix,g in t.groupby(groups+["condition"]):
        meta=dict(zip(groups+["condition"],ix),n_subjects=g.subject.nunique())
        for col in cols:meta.update(qstats(g[col],col))
        condition.append(meta)
    for ix,g in t.groupby(groups):
        meta=dict(zip(groups,ix),n_subjects=g.subject.nunique())
        for left,right in CONTRASTS:
            row=dict(**meta,contrast=f"{right}-{left}")
            for col in cols:
                p=g.pivot(index="subject",columns="condition",values=col)
                delta=np.log10(p[right]/p[left]) if log_ratio else p[right]-p[left]
                metric=col+"_log10_ratio" if log_ratio else col+"_change"
                row.update(qstats(delta,metric))
                row[metric+"_n_increase"]=int((delta>0).sum())
                row[metric+"_n_decrease"]=int((delta<0).sum())
            paired.append(row)
    return pd.DataFrame(condition),pd.DataFrame(paired)


def validate(root,subs,m,psd):
    d=read_all(root,"channel_dwt",subs);c=read_all(root,"channel_cwt",subs)
    expected=set(map(tuple,m[(m.reference=="frozen_previous")&m.all_conditions_available][BASE[:3]].to_numpy()))
    support=pd.read_csv(root/f"sub-{subs[0]}"/"frequency_support.csv")
    for sub in subs[1:]:
        pd.testing.assert_frame_equal(support,pd.read_csv(root/f"sub-{sub}"/"frequency_support.csv"))
    assert len(support)==136 and not support.duplicated(["envelope_k","frequency_hz"]).any()
    assert (support.loc[support.supported,"core_cycles"]>=2).all()
    for t,keys,n in ((d,["level","component"],13),(c,["envelope_k","frequency_hz"],136)):
        assert set(map(tuple,t[BASE[:3]].drop_duplicates().to_numpy()))==expected
        assert not t.duplicated(BASE+["channel"]+keys).any()
        for group,g in t.groupby(BASE[:3]):
            assert len(g)==len(CONDITIONS)*len(CHANNELS)*n,group
            assert set(g.condition)==set(CONDITIONS) and set(g.channel)==set(CHANNELS)
    assert np.isfinite(d[["full_rms_uv","core_rms_uv"]]).all().all()
    assert (d[["full_rms_uv","core_rms_uv"]]>0).all().all()
    for level,size in [(5,878),(6,494)]:
        z=d[d.level==level]
        assert set(z.component)=={f"A{level}"}|{f"D{i}" for i in range(1,level+1)}
        assert (z.core_samples==size).all()
        for component,g in z.groupby("component"):
            i=int(component[1:]);hi=250/2**i
            assert np.allclose(g.high_hz,hi/2 if component.startswith("A") else hi)
            assert np.allclose(g.low_hz,0 if component.startswith("A") else hi/2)
    cv=c.merge(support[["envelope_k","frequency_hz","supported"]],on=["envelope_k","frequency_hz"],suffixes=("","_expected"),validate="many_to_one")
    assert len(cv)==len(c) and (cv.supported==cv.supported_expected).all()
    assert c.loc[~c.supported,"intensity_uv2"].isna().all()
    assert np.isfinite(c.loc[c.supported,"intensity_uv2"]).all() and (c.loc[c.supported,"intensity_uv2"]>0).all()
    a=read_all(root,"selection_audit",subs);audit=pd.read_csv(psd/"selection_audit.csv",dtype={"subject":str})
    keys=BASE+["epoch_rank"]
    pd.testing.assert_frame_equal(a.sort_values(keys).reset_index(drop=True),audit.sort_values(keys).reset_index(drop=True),check_dtype=False,check_exact=False,rtol=1e-8,atol=1e-8)
    v=read_all(root,"verification",subs)
    check=read_all(root,"psd_signal_parity",subs)
    assert len(v)==54 and v.verified.all()
    assert check.match.all() and len(check)==len(a.groupby(BASE))*len(CHANNELS)
    r=read_all(root,"dwt_reconstruction",subs)
    assert not r.duplicated(["subject","condition","start_s","channel","level"]).any()
    assert len(r)==a[["subject","condition","start_s"]].drop_duplicates().shape[0]*len(CHANNELS)*2
    assert (r.reconstruction_error_uv<=1e-8).all()
    recon=r.groupby(["subject","level"],as_index=False).agg(n_transformed_electrode_epochs=("channel","size"),max_error_uv=("reconstruction_error_uv","max"))
    return d,c,support,a,v,check,recon


def plot_dwt(g,out):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(10,4.7),sharey=True,layout="constrained")
    comps=["A6","D6","D5","D4","D3","D2","D1"]
    labels=["A6\n0–1.95","D6\n1.95–3.91","D5\n3.91–7.81","D4\n7.81–15.6","D3\n15.6–31.3","D2\n31.3–62.5","D1\n62.5–125"]
    for ax,p,title in zip(axs,POLICIES,["Expanded (N=6)","Stricter (N=5)"]):
        z=g[(g.epoch_budget==4)&(g.level==6)&(g.policy==p)]
        for i,cond in enumerate(CONDITIONS):
            x=z[z.condition==cond].set_index("component").loc[comps]
            y=x.core_rms_uv_median.to_numpy()
            ax.errorbar(np.arange(len(comps))+(i-1)*.19,y,yerr=[y-x.core_rms_uv_q25.to_numpy(),x.core_rms_uv_q75.to_numpy()-y],color=COLORS[cond],marker="o",capsize=3,ls="none",label=cond)
        ax.set(yscale="log",xticks=range(len(comps)),xticklabels=labels,title=title,xlabel="db2 component and nominal frequency range (Hz)")
        ax.tick_params(axis="x",labelsize=8);ax.grid(axis="y",alpha=.2)
    axs[0].set_ylabel("Common-core component RMS (µV)");axs[1].legend(frameon=False)
    fig.suptitle("Discrete wavelets | db2, six levels, four 5 s epochs per state\nParticipant medians and IQR · 1.976 s common core per epoch",fontsize=12)
    fig.savefig(out/"dwt_component_rms.svg");plt.close(fig)


def plot_cwt(g,out):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(9.8,4.6),sharey=True,layout="constrained")
    for ax,p,title in zip(axs,POLICIES,["Expanded (N=6)","Stricter (N=5)"]):
        z=g[(g.epoch_budget==4)&(g.envelope_k==3)&(g.policy==p)&g.supported]
        for cond in CONDITIONS:
            x=z[z.condition==cond].sort_values("frequency_hz")
            ax.plot(x.frequency_hz,x.intensity_uv2_median,color=COLORS[cond],label=cond,lw=1.6)
            ax.fill_between(x.frequency_hz,x.intensity_uv2_q25,x.intensity_uv2_q75,color=COLORS[cond],alpha=.13)
        ax.set(xscale="log",yscale="log",xlim=(.5,30),xticks=[.5,1,2,4,8,16,30],xticklabels=["0.5","1","2","4","8","16","30"],xlabel="Frequency (Hz)",title=title)
        ax.axvspan(.5,z.frequency_hz.min(),color="#d8d8d8",alpha=.5)
        ax.grid(alpha=.16)
    axs[0].set_ylabel("Scale-normalized Morlet intensity (µV²)");axs[1].legend(frameon=False)
    fig.suptitle("Continuous wavelets | cmor1.5-1.0, four 5 s epochs per state\nParticipant medians and IQR · gray: below operational support",fontsize=12)
    fig.savefig(out/"cwt_global_intensity.svg");plt.close(fig)


def plot_tf(root,subs,out):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    maps=[np.load(root/f"sub-{sub}"/"aggregate_time_frequency.npz") for sub in subs]
    f=maps[0]["frequency_hz"];t=maps[0]["time_s"];values={}
    for cond in CONDITIONS:
        x=np.stack([m[f"expanded__{cond}"] for m in maps])
        valid=np.isfinite(x)
        assert (valid==valid[0]).all()
        y=np.full(x.shape[1:],np.nan);y[valid[0]]=np.median(x[:,valid[0]],axis=0);values[cond]=y
    allval=np.concatenate([x[np.isfinite(x)] for x in values.values()])
    norm=LogNorm(vmin=allval.min(),vmax=allval.max())
    fig,axs=plt.subplots(1,3,figsize=(10.5,4.5),sharex=True,sharey=True,layout="constrained")
    cmap=plt.get_cmap("viridis").copy();cmap.set_bad("#dedede")
    for ax,cond in zip(axs,CONDITIONS):
        im=ax.pcolormesh(t,f,values[cond],shading="nearest",cmap=cmap,norm=norm,rasterized=True)
        ax.set(yscale="log",ylim=(.5,30),xlim=(0,5),title=cond,xlabel="Within-epoch time (s)",yticks=[.5,1,2,4,8,16,30],yticklabels=["0.5","1","2","4","8","16","30"])
    axs[0].set_ylabel("Frequency (Hz)")
    fig.colorbar(im,ax=axs,label="Intensity (µV²), log scale",shrink=.9)
    fig.suptitle("Morlet time–frequency illustration | expanded cohort (N=6)\nMedian of participant means · not event-aligned · gray: unsupported",fontsize=12)
    fig.savefig(out/"cwt_time_frequency.svg");plt.close(fig)
    for m in maps:m.close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--context",type=Path,default=Path("results/awake_context"));p.add_argument("--psd",type=Path,default=Path("results/epochwise_psd"))
    a=p.parse_args()
    m=pd.read_csv(a.context/"epochwise_spectral_feasibility.csv",dtype={"subject":str})
    subs=m[(m.reference=="frozen_previous")&(m.policy=="expanded")&(m.epoch_budget==4)&m.all_conditions_available].subject.tolist()
    assert len(subs)==6
    d,c,support,audit,v,parity,recon=validate(a.root,subs,m,a.psd)
    td=matched(d.groupby(BASE+DKEY,as_index=False)[["full_rms_uv","core_rms_uv"]].mean())
    tc=matched(c.groupby(BASE+CKEY,as_index=False).intensity_uv2.mean())
    anchor=tc[tc.frequency_hz.isin(ANCHORS)]
    dg,dp=summaries(td,DKEY,["full_rms_uv","core_rms_uv"])
    cg,_=summaries(tc[tc.supported],CKEY,["intensity_uv2"],log_ratio=True)
    ag,ap=summaries(anchor[anchor.supported],CKEY,["intensity_uv2"],log_ratio=True)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,frame in (("subject_dwt",td),("dwt_group_summary",dg),("dwt_paired_summary",dp),("cwt_curves_4epoch",cg[cg.epoch_budget==4]),("cwt_anchor_subject",anchor),("cwt_anchor_summary",ag),("cwt_paired_summary",ap),("frequency_support",support),("selection_audit",audit),("verification",v),("psd_signal_parity",parity),("reconstruction_summary",recon)):
        frame.to_csv(a.out/(name+".csv"),index=False,float_format="%.10g")
    import matplotlib
    matplotlib.use("Agg");matplotlib.rcParams.update({"svg.fonttype":"none","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    plot_dwt(dg,a.out);plot_cwt(cg,a.out);plot_tf(a.root,subs,a.out)
    print("All source, frozen selection, PSD parity and wavelet invariants passed.")
    print("Unique transformed electrode-epochs:",recon.n_transformed_electrode_epochs.sum()//2,"maximum DWT reconstruction error (µV):",recon.max_error_uv.max())
    print(support[support.supported].groupby("envelope_k").frequency_hz.agg(["min","max","count"]))
    print(ap[(ap.epoch_budget==4)&(ap.envelope_k==3)&(ap.contrast=="SED-EO")][["policy","frequency_hz","n_subjects","intensity_uv2_log10_ratio_median","intensity_uv2_log10_ratio_n_increase"]].to_string(index=False))


if __name__=="__main__":main()
