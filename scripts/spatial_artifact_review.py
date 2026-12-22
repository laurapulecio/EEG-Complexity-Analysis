"""Explore localized high-amplitude channels; post-hoc sensitivity, not bad-channel classifier."""
import argparse
import json
from pathlib import Path
import numpy as np
import mne
from eegstudy.config import CHANNELS,CONDITIONS
from eegstudy.reference import contiguous_epochs,recorded_average_reference
from eegstudy.artifact_qc import common_interval
from reference_review import write_csv

FS=250.
EPOCH=5

def run(pilot_root,review_root,out,plot=True):
    if out.exists():raise ValueError("Choose fresh output")
    out.mkdir(parents=True)
    montage=mne.channels.make_standard_montage("standard_1005").get_positions()["ch_pos"]
    rows=[];windows=[];details=[];plot_cases=[]
    for p in sorted(pilot_root.glob("sub-*")):
        meta=json.loads((p/"run.json").read_text());subject=meta["subject"]
        with np.load(p/"full_scalp_segments.npz",allow_pickle=False) as f:
            names=list(map(str,f["channels"]));active=np.array([n not in meta["reference_excluded"] for n in names])
            coords=np.array([montage[n] for n in names]);ids=np.flatnonzero(active)
            nearest={i:[j for j in np.argsort(np.linalg.norm(coords-coords[i],axis=1)) if j!=i and active[j]][:4] for i in ids}
            x={c:f[f"recorded_average_eog_{c}"] for c in CONDITIONS};target=[names.index(ch) for ch in CHANNELS]
        local=[]
        for c,a in x.items():
            for ep,b in enumerate(contiguous_epochs(a,FS,EPOCH)):
                ptp=np.ptp(b,axis=1)*1e6
                r=np.corrcoef(b[ids])
                loc={k:i for i,k in enumerate(ids)}
                for i in ids:
                    nb=nearest[i];den=np.median(ptp[nb]);ratio=ptp[i]/den if den>0 else np.inf
                    med=float(np.median(np.abs(r[loc[i],[loc[j] for j in nb]])))
                    flag=bool(ptp[i]>150 and ratio>2 and med<.4)
                    row=dict(subject=subject,condition=c,epoch=ep,channel=names[i],neighbors=";".join(names[j] for j in nb),
                         ptp_uv=float(ptp[i]),ptp_ratio=float(ratio),median_abs_neighbor_r=med,localized_high_amplitude=flag)
                    local.append(row)
                    if plot and ptp[i]>150:plot_cases.append((subject,c,ep,names[i],i,nb,b.copy(),names))
        rows.extend(local)
        persistent=sorted({r["channel"] for r in local if r["localized_high_amplitude"] and
                          sum(q["condition"]==r["condition"] and q["channel"]==r["channel"] and q["localized_high_amplitude"] for q in local)>=3})
        # Post-hoc exploratory leave-channel-out comparison only. No automatic target removal.
        proposed=[n for n in persistent if n not in CHANNELS]
        details.append(dict(subject=subject,localized_candidates=";".join(persistent),sensitivity_excluded=";".join(proposed)))
        mark=np.array([a and n not in proposed for a,n in zip(active,names)])
        # Read previously fixed hard technical mask and advisory flags, NOT feature results.
        import pandas as pd
        review=pd.read_csv(review_root/p.name/"epoch_review.csv",keep_default_na=False)
        by_policy={}
        for c,a in x.items():
            part=review[review.condition==c].sort_values("epoch")
            tech=part.technical_ok.to_numpy(dtype=bool)
            no_advisory=(~part.ocular_advisory.to_numpy(dtype=bool)) & (part.hf_advisory_channels=="").to_numpy() & (part.jump_advisory_channels=="").to_numpy()
            eeg=contiguous_epochs(a,FS,EPOCH)
            revised=recorded_average_reference(a,mark)
            rev=contiguous_epochs(revised,FS,EPOCH)
            base=tech & (np.ptp(eeg[:,active],axis=2)*1e6<=150).all(axis=1)
            after=tech & (np.ptp(rev[:,mark],axis=2)*1e6<=150).all(axis=1)
            flags=dict(original_scalp150=base,original_plus_advisory_guard=base & no_advisory,
                       spatial_sensitivity_scalp150=after,spatial_sensitivity_plus_advisory_guard=after & no_advisory)
            for k,m in flags.items():by_policy.setdefault(k,[]).append(m)
            delta=np.sqrt(np.mean((revised[target]-a[target])**2))*1e6
            for policy,m in flags.items():windows.append(dict(subject=subject,condition=c,policy=policy,
                accepted_epochs=int(m.sum()),mask="".join("1" if z else "0" for z in m),
                matched_30s_available=None,matched_start_s=None,matched_end_s=None,
                target_change_rms_uv=float(delta) if policy.startswith("spatial") else 0.))
        for policy,m in by_policy.items():
            a=common_interval(m,6)
            windows.append(dict(subject=subject,condition="all_matched",policy=policy,accepted_epochs=None,mask=None,
                matched_30s_available=a is not None,matched_start_s=5*a[0] if a else None,matched_end_s=5*a[1] if a else None,
                target_change_rms_uv=None))
    write_csv(out/"spatial_epochs.csv",rows);write_csv(out/"spatial_candidates.csv",details);write_csv(out/"spatial_sensitivity.csv",windows)
    # Show every >150 µV candidate, with its four nearest active electrodes.
    if plot_cases:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,axs=plt.subplots((len(plot_cases)+2)//3,3,figsize=(13,3.1*((len(plot_cases)+2)//3)),squeeze=False)
        t=np.arange(1250)/FS
        for ax,(sub,c,ep,ch,i,nb,b,names) in zip(axs.flat,plot_cases):
            for k,j in enumerate([i]+nb):ax.plot(t,b[j]*1e6+k*100,lw=.7,color="#b23d38" if j==i else "#3779a5")
            ax.set_yticks(np.arange(5)*100,[ch]+[names[j] for j in nb],fontsize=8);ax.set_title(f"{sub} {c} {ep*5}–{(ep+1)*5}s",fontsize=9)
            ax.set_xlim(0,5);ax.set_ylim(-220,620)
        for ax in axs.flat[len(plot_cases):]:ax.axis("off")
        fig.suptitle("All >150 µV scalp cases with nearest electrodes | red: high-amplitude channel | 100 µV spacing")
        fig.tight_layout();fig.savefig(out/"spatial_review.png",dpi=150);plt.close(fig)
    (out/"run.json").write_text(json.dumps(dict(status="post-hoc sensitivity only; not approved exclusion",
        rule=">150 uV p2p, >2x four-neighbor median p2p, median absolute neighbor r <.4, at least 3 epochs in one condition",
        montage="approximate standard 1005",advisory_guard="original ocular/HF/jump flags retained, no recomputation",
        re_reference="mean of existing EOG regression residuals on revised fixed scalp set; linear operation equivalent because regressors and fitting intervals unchanged"),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--review-root",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    p.add_argument("--no-plot",action="store_true",help="Skip the potentially very large local montage")
    a=p.parse_args();run(a.pilot_root,a.review_root,a.out,plot=not a.no_plot)
