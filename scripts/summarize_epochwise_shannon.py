"""Equal-participant descriptive Shannon summaries, historical comparison and plots."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from eegstudy.config import CHANNELS, CONDITIONS
from recalculate_epochwise_shannon import BINS
from summarize_epochwise_psd import read_all, qstats

MODES=("amplitude","standardized")
METRICS=["pooled_bits","mean_epoch_bits","heterogeneity_bits","sd_uv"]
KEYS=["subject","policy","epoch_budget","condition","mode","bins"]
COLORS={"EO":"#1876a3","EC":"#25846f","SED":"#be673d"}
CONTRASTS=(("EO","EC"),("EO","SED"),("EC","SED"))


def check_entropy(b,m,edges):
    exp=m[(m.reference=="frozen_previous")&m.all_conditions_available]
    expected=set(map(tuple,exp[["subject","policy","epoch_budget"]].to_numpy()))
    actual=set(map(tuple,b[["subject","policy","epoch_budget"]].drop_duplicates().to_numpy()))
    if expected!=actual:raise ValueError("Frozen cohort mismatch")
    if b.duplicated(KEYS+["channel"]).any():raise ValueError("Duplicate entropy observation")
    for k,z in b.groupby(["subject","policy","epoch_budget"]):
        if len(z)!=len(CONDITIONS)*len(CHANNELS)*len(BINS)*len(MODES):
            raise ValueError(f"Incomplete sensitivity grid for {k}")
        if set(z.condition)!=set(CONDITIONS) or set(z.channel)!=set(CHANNELS) or set(z["bins"])!=set(BINS) or set(z["mode"])!=set(MODES):
            raise ValueError(f"Invalid sensitivity grid for {k}")
    if not (b.sample_count==b.epoch_budget*1250).all():raise ValueError("Unexpected signal sample count")
    if not np.isfinite(b[METRICS].to_numpy()).all():raise ValueError("Invalid entropy estimates")
    if (b[["pooled_bits","mean_epoch_bits","heterogeneity_bits"]]<-1e-10).any().any():
        raise ValueError("Negative entropy")
    if (b.pooled_bits>np.log2(b["bins"])+1e-10).any():raise ValueError("Entropy exceeds log2 bins")
    np.testing.assert_allclose(b.pooled_bits-b.mean_epoch_bits,b.heterogeneity_bits,atol=1e-10)
    if edges.duplicated(["subject","channel","mode","bins"]).any() or (edges.edge_high<=edges.edge_low).any():
        raise ValueError("Non-unique or invalid edges")
    if len(edges)!=b.subject.nunique()*len(CHANNELS)*len(MODES)*len(BINS):
        raise ValueError("Incomplete shared edge table")
    np.testing.assert_allclose(edges.bin_width,(edges.edge_high-edges.edge_low)/edges["bins"],rtol=1e-12)


def matched_subset(t):
    e=t[t.policy=="expanded"].copy();s=t[t.policy=="buffer_outside_awake"]
    keys=["subject","epoch_budget","mode","bins"]
    e=e.merge(s[keys].drop_duplicates(),on=keys,how="inner")
    e["policy"]="expanded_matched_strict"
    return pd.concat([t,e],ignore_index=True)


def summaries(t):
    condition=[];paired=[];individual=[]
    for keys,g in t.groupby(["policy","epoch_budget","mode","bins","condition"]):
        meta=dict(zip(["policy","epoch_budget","mode","bins","condition"],keys),n_subjects=g.subject.nunique())
        row=meta.copy()
        for col in METRICS:row.update(qstats(g[col],col))
        condition.append(row)
    for keys,g in t.groupby(["policy","epoch_budget","mode","bins"]):
        meta=dict(zip(["policy","epoch_budget","mode","bins"],keys),n_subjects=g.subject.nunique())
        grids={col:g.pivot(index="subject",columns="condition",values=col) for col in METRICS}
        for left,right in CONTRASTS:
            row=dict(**meta,contrast=f"{right}-{left}")
            d={col:q[right]-q[left] for col,q in grids.items()}
            for col in METRICS:row.update(qstats(d[col],col+"_change"))
            diff=d["pooled_bits"]
            row.update(n_increase=int((diff>0).sum()),n_decrease=int((diff<0).sum()),n_equal=int((diff==0).sum()))
            paired.append(row)
            for sub in diff.index:
                individual.append(dict(subject=sub,**{k:v for k,v in meta.items() if k!="n_subjects"},contrast=row["contrast"],
                                       **{col+"_change":z[sub] for col,z in d.items()}))
    return pd.DataFrame(condition),pd.DataFrame(paired),pd.DataFrame(individual)


def historical_compare(t,history):
    h=history[(history.band=="broadband")&(history.metric=="historical_amplitude_entropy_bits")]
    if h.duplicated(["subject","condition","channel"]).any():raise ValueError("Duplicate archived amplitude entropy")
    p=h.groupby(["subject","condition"]).agg(historical_bits=("value","mean"),n_channels=("channel","nunique")).reset_index()
    if not (p.n_channels==len(CHANNELS)).all():raise ValueError("Incomplete historical channels")
    d=t[(t["mode"]=="amplitude")&(t["bins"]==100)&(t.epoch_budget==4)]
    joined=d[["subject","policy","condition","pooled_bits"]].merge(p,on=["subject","condition"],how="left",validate="many_to_one")
    if joined.historical_bits.isna().any():raise ValueError("Missing matching historical observations")
    out=[]
    for policy,g in joined.groupby("policy"):
        for label,col in (("historical","historical_bits"),("recalculated","pooled_bits")):
            w=g.pivot(index="subject",columns="condition",values=col)
            lowest=int(((w.EO<w.EC)&(w.EO<w.SED)).sum())
            row=dict(policy=policy,estimator=label,n_subjects=len(w),n_eo_lowest=lowest)
            for cond in CONDITIONS:row.update(qstats(w[cond],cond+"_bits"))
            for left,right in CONTRASTS:
                diff=w[right]-w[left]
                row.update(qstats(diff,f"{right}_minus_{left}_bits"))
                row[f"n_{right}_greater_{left}"]=int((diff>0).sum())
            out.append(row)
    return joined,pd.DataFrame(out)


def plot_entropy(t,out):
    import matplotlib.pyplot as plt
    x=t[(t.epoch_budget==4)&(t["bins"]==100)&t.policy.isin(["expanded","buffer_outside_awake"])]
    fig,axs=plt.subplots(2,2,figsize=(9.5,6.8),sharey="col",layout="constrained")
    for j,mode in enumerate(MODES):
        vals=x[x["mode"]==mode].pooled_bits
        low=max(0,vals.min()-.12);high=min(np.log2(100),vals.max()+.12)
        for i,policy in enumerate(("expanded","buffer_outside_awake")):
            ax=axs[i,j]
            d=x[(x["mode"]==mode)&(x.policy==policy)].pivot(index="subject",columns="condition",values="pooled_bits")[list(CONDITIONS)]
            for _,r in d.iterrows():ax.plot(range(3),r,color="#687b87",alpha=.63,lw=1.2,marker="o",ms=3)
            m=d.median(axis=0)
            ax.plot(range(3),m,color="#182f3a",lw=1.9)
            for k,cond in enumerate(CONDITIONS):ax.scatter(k,m[cond],color=COLORS[cond],s=46,edgecolor="white",linewidth=.7,zorder=3)
            ax.set(xticks=range(3),xticklabels=list(CONDITIONS),ylim=(low,high))
            ax.grid(axis="y",alpha=.2)
            if i==0:ax.set_title("Common amplitude bins" if j==0 else "After condition-level standardization")
            if j==0:ax.set_ylabel(("Expanded (N=6)" if i==0 else "Stricter (N=5)")+"\nShannon entropy (bits)")
    fig.suptitle("Broadband amplitude Shannon entropy | 4 × 5 s, 100 shared bins\nThin lines: individual participants · dark line: median · panels use separate amplitude scales",fontsize=12)
    fig.savefig(out/"paired_shannon_entropy.svg");plt.close(fig)


def plot_sensitivity(p,out):
    import matplotlib.pyplot as plt
    x=p[(p.epoch_budget==4)&p.policy.isin(["expanded","buffer_outside_awake"])&p.contrast.isin(["EC-EO","SED-EO"])]
    fig,axs=plt.subplots(2,2,figsize=(9.5,6.3),sharex=True,layout="constrained")
    # Keep identical paired-change scales across both policies within each mode.
    for j,mode in enumerate(MODES):
        d=x[x["mode"]==mode]
        lo=min(-.05,d.pooled_bits_change_q25.min()-.1);hi=max(.05,d.pooled_bits_change_q75.max()+.1)
        for i,policy in enumerate(("expanded","buffer_outside_awake")):
            ax=axs[i,j]
            for contrast,color,offset in (("EC-EO",COLORS["EC"],-.08),("SED-EO",COLORS["SED"],.08)):
                g=d[(d.policy==policy)&(d.contrast==contrast)].sort_values("bins")
                y=g.pooled_bits_change_median.to_numpy()
                err=np.vstack([y-g.pooled_bits_change_q25.to_numpy(),g.pooled_bits_change_q75.to_numpy()-y])
                ax.errorbar(np.arange(3)+offset,y,yerr=err,lw=1.35,marker="o",capsize=3,color=color,label=contrast.replace("-"," − "))
            ax.axhline(0,color="#7c8790",lw=.8)
            ax.set(xticks=range(3),xticklabels=list(BINS),ylim=(lo,hi),xlabel="Shared bins")
            ax.grid(axis="y",alpha=.2);ax.tick_params(labelbottom=True)
            if i==0:ax.set_title("Amplitude" if j==0 else "Standardized shape")
            if j==0:ax.set_ylabel(("Expanded (N=6)" if i==0 else "Stricter (N=5)")+"\nPaired change (bits)")
    axs[0,1].legend(frameon=False,loc="best")
    fig.suptitle("Sensitivity to histogram discretization | medians and interquartile ranges\nPaired changes from eyes open; each participant counted once",fontsize=12)
    fig.savefig(out/"shannon_bin_sensitivity.svg");plt.close(fig)


def summarize(root,context,psd,historical,out):
    m=pd.read_csv(context/"epochwise_spectral_feasibility.csv",dtype={"subject":str})
    subs=m[(m.reference=="frozen_previous")&(m.policy=="expanded")&(m.epoch_budget==4)&m.all_conditions_available].subject.tolist()
    if len(subs)!=6:raise ValueError("Frozen cohort not six")
    out.mkdir(parents=True,exist_ok=False)
    b=read_all(root,"channel_entropy",subs);edges=read_all(root,"histogram_edges",subs)
    check_entropy(b,m,edges)
    a=read_all(root,"selection_audit",subs);audit=pd.read_csv(psd/"selection_audit.csv",dtype={"subject":str})
    keys=["subject","policy","epoch_budget","condition","epoch_rank"]
    pd.testing.assert_frame_equal(a.sort_values(keys).reset_index(drop=True),audit.sort_values(keys).reset_index(drop=True),
                                  check_dtype=False,check_exact=False,rtol=1e-8,atol=1e-8)
    v=read_all(root,"verification",subs)
    if len(v)!=54 or not v.verified.all():raise ValueError("Source verification incomplete")
    check=read_all(root,"psd_signal_parity",subs)
    if not check.match.all() or len(check)!=len(audit.groupby(["subject","policy","epoch_budget","condition"]))*5:
        raise ValueError("PSD parity incomplete")
    t=matched_subset(b.groupby(KEYS,as_index=False)[METRICS].mean())
    summary,paired,individual=summaries(t)
    h=pd.read_csv(historical,dtype={"subject":str})
    comp,hs=historical_compare(t,h)
    for fname,data in (("subject_channel_entropy",b),("histogram_edges",edges),("subject_entropy",t),
                       ("condition_summary",summary),("paired_change_summary",paired),
                       ("historical_comparison_by_subject",comp),("historical_comparison_summary",hs),
                       ("selection_audit",a),("verification",v),("psd_signal_parity",check)):
        data.to_csv(out/(fname+".csv"),index=False,float_format="%.10g")
    individual.to_csv(root/"individual_paired_changes.csv",index=False,float_format="%.10g")
    import matplotlib
    matplotlib.use("Agg");matplotlib.rcParams.update({"svg.fonttype":"none","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    plot_entropy(t,out);plot_sensitivity(paired,out)
    print(summary[(summary.epoch_budget==4)&(summary["bins"]==100)][["policy","mode","condition","n_subjects","pooled_bits_median","mean_epoch_bits_median","heterogeneity_bits_median"]].to_string(index=False))
    print("All frozen selection, source, PSD signal parity, and entropy invariants passed.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--context",type=Path,default=Path("results/awake_context"))
    p.add_argument("--psd",type=Path,default=Path("results/epochwise_psd"))
    p.add_argument("--historical",type=Path,default=Path("results/historical/amplitude_entropy.csv"))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    summarize(a.root,a.context,a.psd,a.historical,a.out)
