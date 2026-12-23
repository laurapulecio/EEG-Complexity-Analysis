"""Participant-level descriptive spectra, bands, paired changes and vector plots."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from eegstudy.config import CHANNELS, CONDITIONS

BANDS=("delta","theta","alpha","gap_12_13","beta","broadband")
DISPLAY_BANDS=("delta","theta","alpha","beta")
COLORS={"EO":"#1876a3","EC":"#25846f","SED":"#be673d"}
KEYS=["subject","policy","epoch_budget","window_s","condition"]
METRICS=[f"{b}_{unit}" for b in BANDS for unit in ("uv2","pct")]


def read_all(root,name,subjects):
    parts=[]
    for sub in subjects:
        p=root/f"sub-{sub}"/f"{name}.csv"
        if not p.is_file():raise FileNotFoundError(p)
        parts.append(pd.read_csv(p,dtype={"subject":str}))
    return pd.concat(parts,ignore_index=True)


def check_exact_cohort(b,manifest):
    m=manifest[(manifest.reference=="frozen_previous")&manifest.all_conditions_available]
    expected=set(map(tuple,m[["subject","policy","epoch_budget"]].to_numpy()))
    actual=set(map(tuple,b[["subject","policy","epoch_budget"]].drop_duplicates().to_numpy()))
    if actual!=expected:raise ValueError(f"Cohort mismatch: missing {expected-actual}, extra {actual-expected}")
    if b.duplicated(KEYS+["channel"]).any():raise ValueError("Duplicate subject/channel band result")
    for _,z in b.groupby(["subject","policy","epoch_budget"]):
        if set(z.window_s)!={2.,5.}:raise ValueError("Missing estimator sensitivity")
    for k,z in b.groupby(["subject","policy","epoch_budget","window_s"]):
        if len(z)!=15 or set(z.condition)!=set(CONDITIONS) or set(z.channel)!=set(CHANNELS):
            raise ValueError(f"Unbalanced subject data {k}")
    if not np.isfinite(b[METRICS].to_numpy()).all() or (b[METRICS]<0).any().any():
        raise ValueError("Nonfinite or negative power")
    np.testing.assert_allclose(b[[c+"_pct" for c in BANDS[:-1]]].sum(axis=1),100,rtol=1e-10,atol=1e-7)
    np.testing.assert_allclose(b[[c+"_uv2" for c in BANDS[:-1]]].sum(axis=1),b.broadband_uv2,rtol=1e-10,atol=1e-8)


def qstats(x, prefix):
    return {f"{prefix}_median":float(np.median(x)),f"{prefix}_q25":float(np.quantile(x,.25)),
            f"{prefix}_q75":float(np.quantile(x,.75))}


def add_matched_subset(table):
    """Retain an expanded subset with the same participants as strict, per budget/window."""
    p=table[table.policy=="expanded"].copy();strict=table[table.policy=="buffer_outside_awake"]
    keys=["subject","epoch_budget","window_s"]
    p=p.merge(strict[keys].drop_duplicates(),on=keys,how="inner")
    p["policy"]="expanded_matched_strict"
    return pd.concat([table,p],ignore_index=True)


def band_summary(part):
    rows=[];changes=[];individual=[]
    for (policy,budget,window,cond),d in part.groupby(["policy","epoch_budget","window_s","condition"]):
        for band in BANDS:
            rows.append(dict(policy=policy,epoch_budget=budget,window_s=window,condition=cond,band=band,n_subjects=d.subject.nunique(),
                             **qstats(d[band+"_uv2"],"absolute_uv2"),**qstats(d[band+"_pct"],"relative_pct")))
    for (policy,budget,window),d in part.groupby(["policy","epoch_budget","window_s"]):
        for band in BANDS:
            r=d.pivot(index="subject",columns="condition",values=band+"_pct")
            p=d.pivot(index="subject",columns="condition",values=band+"_uv2")
            for left,right in (("EO","EC"),("EO","SED"),("EC","SED")):
                diff=r[right]-r[left];db=10*np.log10(p[right]/p[left])
                if not np.isfinite(db).all():raise ValueError("Nonpositive absolute power ratio")
                for s in r.index:
                    individual.append(dict(subject=s,policy=policy,epoch_budget=budget,window_s=window,band=band,
                                            contrast=f"{right}-{left}",relative_change_pp=float(diff[s]),absolute_change_db=float(db[s])))
                changes.append(dict(policy=policy,epoch_budget=budget,window_s=window,band=band,
                                    contrast=f"{right}-{left}",n_subjects=len(r),n_relative_positive=int((diff>0).sum()),
                                    n_relative_negative=int((diff<0).sum()),**qstats(diff,"relative_change_pp"),
                                    **qstats(db,"absolute_change_db")))
    return pd.DataFrame(rows),pd.DataFrame(changes),pd.DataFrame(individual)


def plot_spectra(group,out):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(10.6,4.5),sharey=True,layout="constrained")
    for ax,policy,title in zip(axs,["expanded","buffer_outside_awake"],["Expanded awake search · N=6","Stricter mask · N=5"]):
        d=group[(group.policy==policy)&(group.epoch_budget==4)&(group.window_s==5)]
        for cond in CONDITIONS:
            z=d[d.condition==cond].sort_values("frequency_hz")
            ax.plot(z.frequency_hz,z.median_uv2_hz,color=COLORS[cond],label=cond,lw=1.8)
            ax.fill_between(z.frequency_hz,z.q25_uv2_hz,z.q75_uv2_hz,color=COLORS[cond],alpha=.13,lw=0)
        for f in (4,8,12,13):ax.axvline(f,lw=.6,color="#999999",alpha=.6)
        ax.set(xlim=(.5,30),yscale="log",xlabel="Frequency (Hz)",title=title)
        ax.grid(axis="y",alpha=.2)
    axs[0].set_ylabel("Median participant PSD (µV²/Hz)")
    axs[1].legend(frameon=False,loc="upper right")
    fig.suptitle("Epoch-wise EEG power spectral density | 4 × 5 s per state\nLines: participant medians · shading: interquartile range · no statistical inference",fontsize=13)
    fig.savefig(out/"epochwise_psd.svg");plt.close(fig)


def plot_bands(part,out):
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(2,4,figsize=(12.4,6.7),sharex=True,sharey="col",layout="constrained")
    shown=part[(part.policy.isin(["expanded","buffer_outside_awake"]))&(part.epoch_budget==4)&(part.window_s==5)]
    y_max={band:float(np.ceil(shown[band+"_pct"].max()*1.06/5)*5) for band in DISPLAY_BANDS}
    for i,policy in enumerate(("expanded","buffer_outside_awake")):
        d=part[(part.policy==policy)&(part.epoch_budget==4)&(part.window_s==5)]
        for j,band in enumerate(DISPLAY_BANDS):
            ax=axs[i,j];z=d.pivot(index="subject",columns="condition",values=band+"_pct")[list(CONDITIONS)]
            for _,row in z.iterrows():
                ax.plot(range(3),row,color="#687b87",alpha=.55,lw=1.15,marker="o",ms=2.5)
            for k,cond in enumerate(CONDITIONS):ax.scatter(k,z[cond].median(),s=42,color=COLORS[cond],edgecolor="white",linewidth=.7,zorder=3)
            ax.plot(range(3),z.median(axis=0),color="#182f3a",lw=1.7,zorder=2)
            ax.set_xticks(range(3),list(CONDITIONS));ax.tick_params(labelbottom=True);ax.grid(axis="y",alpha=.2)
            if i==0:ax.set_title(band.capitalize())
            if j==0:ax.set_ylabel(("Expanded (N=6)" if i==0 else "Stricter (N=5)")+"\nRelative power (%)")
            ax.set_ylim(0,y_max[band])
    fig.suptitle("Relative band power | matching four epochs per condition\nThin lines: individual participants · dark line: median · not independent channel observations",fontsize=13)
    fig.savefig(out/"paired_relative_band_power.svg");plt.close(fig)


def summarize(root,context,out):
    manifest=pd.read_csv(context/"epochwise_spectral_feasibility.csv",dtype={"subject":str})
    subjects=manifest[(manifest.reference=="frozen_previous")&(manifest.policy=="expanded")&(manifest.epoch_budget==4)&manifest.all_conditions_available].subject.tolist()
    if len(subjects)!=6:raise ValueError("Previously frozen N=6 cohort differs")
    out.mkdir(parents=True,exist_ok=False)
    b=read_all(root,"channel_band_power",subjects)
    check_exact_cohort(b,manifest)
    a=read_all(root,"selection_audit",subjects)
    for k,z in a.groupby(["subject","policy","epoch_budget","condition"]):
        if len(z)!=k[2] or not z.guarded.all() or z.start_s.duplicated().any():
            raise ValueError(f"Failed selection audit {k}")
    v=read_all(root,"verification",subjects)
    if len(v)!=54 or not v.verified.all():raise ValueError("Incomplete file verification")
    ps=read_all(root,"channel_psd",subjects)
    if ps.duplicated(KEYS+["frequency_hz"]).any() or (ps[list(CHANNELS)]<0).any().any():
        raise ValueError("PSD grid inconsistency")
    # Round only exported display precision; operations use full precision.
    b.to_csv(out/"subject_channel_band_power.csv",index=False,float_format="%.9g")
    a.to_csv(out/"selection_audit.csv",index=False,float_format="%.9g")
    v.to_csv(out/"verification.csv",index=False)
    part=b.groupby(KEYS,as_index=False)[METRICS].mean()
    part=add_matched_subset(part)
    part.to_csv(out/"subject_band_power.csv",index=False,float_format="%.9g")
    summary,changes,individual=band_summary(part)
    summary.to_csv(out/"band_summary.csv",index=False,float_format="%.9g")
    changes.to_csv(out/"paired_change_summary.csv",index=False,float_format="%.9g")
    # Individual contrasts can be regenerated directly from subject_band_power.csv.
    individual.to_csv(root/"individual_paired_changes.csv",index=False,float_format="%.9g")
    # Save compact per-subject five-channel spectra, and primary/strict aggregate curves;
    # full five-electrode per-frequency spectra remain local and reproducible.
    subject_ps=ps[KEYS+["frequency_hz"]].copy()
    subject_ps["psd_uv2_hz"]=ps[list(CHANNELS)].mean(axis=1)
    subject_ps=add_matched_subset(subject_ps)
    subject_ps.to_csv(root/"subject_mean_psd.csv",index=False,float_format="%.9g")
    grid=[]
    for keys,d in subject_ps[(subject_ps.window_s==5)&(subject_ps.frequency_hz>=.5)&(subject_ps.frequency_hz<=30)].groupby(["policy","epoch_budget","window_s","condition","frequency_hz"]):
        z=d.psd_uv2_hz
        grid.append(dict(zip(["policy","epoch_budget","window_s","condition","frequency_hz"],keys),
                         n_subjects=d.subject.nunique(),median_uv2_hz=z.median(),q25_uv2_hz=z.quantile(.25),q75_uv2_hz=z.quantile(.75)))
    group=pd.DataFrame(grid)
    # Compact primary group curves only in Git; budget=6 curves remain in local output.
    group.to_csv(root/"group_psd_all_budgets.csv",index=False,float_format="%.9g")
    group[group.epoch_budget==4].to_csv(out/"group_psd_4epoch.csv",index=False,float_format="%.9g")
    import matplotlib
    matplotlib.use("Agg");matplotlib.rcParams.update({"svg.fonttype":"none","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    plot_spectra(group,out);plot_bands(part,out)
    print(summary[(summary.epoch_budget==4)&(summary.window_s==5)&(summary.band.isin(DISPLAY_BANDS))][["policy","condition","band","n_subjects","relative_pct_median","absolute_uv2_median"]].to_string(index=False))
    print("Source, exact cohort, selected epochs and power partition checks passed.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--context",type=Path,default=Path("results/awake_context"))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    summarize(a.root,a.context,a.out)
