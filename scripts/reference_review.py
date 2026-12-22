"""Compare original recording reference and full recorded-scalp average, with independent QC.

No variant is selected by its entropy ordering. Outputs are exploratory.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import mne
from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording, validate_triplet
from eegstudy.reference import recorded_average_reference, contiguous_epochs, longest_clean_run, auxiliary_types
from eegstudy.artifacts import fit_eog_regression
from eegstudy.pipeline import analyze_segments
from eegstudy.metrics import pooled_histogram_edges, shannon_entropy

EOG=("VEOG","HEOG")
FS=250.
N=15000
VARIANTS=("filter_only","eog_regression","recorded_average","recorded_average_eog","average_with_zero_eog")
THRESHOLDS=(100,150,200)
def write_csv(path,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

def full_segment(header, *, return_aux=False):
    validate_triplet(header)
    raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
    aux=auxiliary_types(raw.ch_names)
    raw.set_channel_types(aux,verbose="ERROR")
    eeg=[c for c,t in zip(raw.ch_names,raw.get_channel_types()) if t=="eeg"]
    if not set(CHANNELS)<=set(eeg):
        raise ValueError("Missing target channels")
    names=eeg+list(EOG)
    raw.pick(names).reorder_channels(names).load_data(verbose="ERROR")
    raw.filter(.1,30.,picks=names,method="fir",fir_design="firwin",n_jobs=1,verbose="ERROR")
    raw.resample(FS,n_jobs=1,verbose="ERROR")
    if raw.n_times<N: raise ValueError("Short recording")
    start=(raw.n_times-N)//2
    data=raw.get_data(start=start,stop=start+N)
    if not np.isfinite(data).all(): raise ValueError("Nonfinite recording")
    result=(eeg,data[:len(eeg)],data[len(eeg):],start/FS)
    return (*result,aux) if return_aux else result

def diagnostic_rows(c,variant,x,eog):
    r=np.corrcoef(np.vstack([x,eog]))
    k=x.shape[0]
    return dict(condition=c,variant=variant,
                median_eeg_pair_r=float(np.median(r[:k,:k][np.triu_indices(k,1)])),
                median_abs_veog_r=float(np.median(np.abs(r[:k,k]))),
                median_abs_heog_r=float(np.median(np.abs(r[:k,k+1]))),
                rms_uv=float(np.sqrt(np.mean(x*x))*1e6),
                peak_abs_uv=float(np.max(np.abs(x))*1e6))

def plot_trace_check(out, signals):
    """Display identical 10 s excerpts with fixed vertical offsets across variants."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(3,3,figsize=(13,8),sharex=True)
    variants=("filter_only","recorded_average","recorded_average_eog")
    order=("Fz","C3","C4","P3","P4")
    t=np.arange(int(10*FS))/FS
    for i,c in enumerate(CONDITIONS):
        for j,v in enumerate(variants):
            ax=axs[i,j]; x=signals[v][c]
            for k,n in enumerate(order):
                ax.plot(t,x[CHANNELS.index(n),:len(t)]*1e6+k*100,lw=.6)
            ax.set_title(f"{c} / {v}",fontsize=9)
            ax.set_ylim(-220,620)
            ax.set_yticks(np.arange(len(order))*100,order)
    for ax in axs[-1]: ax.set_xlabel("Time (s)")
    fig.suptitle("Identical 10-second windows, 100 µV channel spacing")
    fig.tight_layout(); fig.savefig(out/"trace_visual_check.png",dpi=120); plt.close(fig)

def run(root,subject,out,run_autoreject=False):
    out=Path(out)
    if out.exists(): raise ValueError("Use fresh output path")
    raw_data={}; channel_qc=[]; starts={}; common=None; aux_by_condition={}
    for c in CONDITIONS:
        names,x,eog,start,aux=full_segment(find_recording(root,subject,c),return_aux=True)
        aux_by_condition[c]=aux
        if common is not None and names!=common: raise ValueError("Channel montage differs across conditions")
        common=names
        raw_data[c]=(x,eog)
        starts[c]=start
        rms=np.sqrt(np.mean(x*x,axis=1))*1e6
        p2p=np.ptp(x,axis=1)*1e6
        # Fixed technical screen for flat channels only; outliers are advisory.
        lr=np.log(np.maximum(rms,np.finfo(float).tiny)); mad=np.median(np.abs(lr-np.median(lr)))
        z=.67449*(lr-np.median(lr))/mad if mad>0 else np.zeros_like(lr)
        for name,r,p,q in zip(names,rms,p2p,z):
            channel_qc.append(dict(condition=c,channel=name,rms_uv=r,peak_to_peak_uv=p,
                log_rms_robust_z=q,flat_flag=bool(p<1.),rms_outlier_flag=bool(abs(q)>5)))
        print(f"Loaded {c}: {len(names)} EEG, two EOG; {start:.1f}s",flush=True)
    # Use same set across conditions; never silently exclude target channels.
    excluded=sorted({r["channel"] for r in channel_qc if r["flat_flag"]})
    advisory=sorted({r["channel"] for r in channel_qc if r["rms_outlier_flag"]})
    if set(excluded)&set(CHANNELS):
        raise ValueError(f"Flat study channel(s): {excluded}")
    use=np.array([ch not in excluded for ch in common])
    target=[common.index(ch) for ch in CHANNELS]
    signals={v:{} for v in VARIANTS}; all_scalp={v:{} for v in VARIANTS}
    qc=[]; threshold=[]
    for c,(x,eog) in raw_data.items():
        avg=recorded_average_reference(x,include=use)
        zero=recorded_average_reference(x,include=use,implicit_zero=True)
        variants={"filter_only":x,"eog_regression":fit_eog_regression(x,eog).apply(x,eog),
                  "recorded_average":avg,
                  "recorded_average_eog":fit_eog_regression(avg,eog).apply(avg,eog),
                  "average_with_zero_eog":fit_eog_regression(zero,eog).apply(zero,eog)}
        for name,arr in variants.items():
            all_scalp[name][c]=arr
            signals[name][c]=arr[target]
            qc.append(diagnostic_rows(c,name,arr[target],eog))
            e=contiguous_epochs(arr,FS)
            ptp=np.ptp(e,axis=2)*1e6
            for limit in THRESHOLDS:
                good_target=np.all(ptp[:,target]<=limit,axis=1)
                good_scalp=np.all(ptp[:,use]<=limit,axis=1)
                threshold.append(dict(condition=c,variant=name,threshold_uv=limit,n_epochs=len(e),
                    target_clean_epochs=int(good_target.sum()),scalp_clean_epochs=int(good_scalp.sum()),
                    longest_target_contiguous_s=5*longest_clean_run(good_target),
                    longest_scalp_contiguous_s=5*longest_clean_run(good_scalp),
                    flagged_scalp_channel_epochs=int((ptp[:,use]>limit).sum())))
    edges={ch:pooled_histogram_edges([signals[v][c][i] for v in VARIANTS for c in CONDITIONS])
           for i,ch in enumerate(CHANNELS)}
    rows=[]
    for v,segments in signals.items():
        for row in analyze_segments(subject,segments,FS):
            row["variant"]=v
            row["within_variant_entropy_bits"]=row.pop("amplitude_entropy_bits")
            row["joint_pooled_entropy_bits"]=(shannon_entropy(segments[row["condition"]][CHANNELS.index(row["channel"])],
                              edges[row["channel"]]) if row["band"]=="broadband" else None)
            rows.append(row)
    out.mkdir(parents=True)
    write_csv(out/"channel_qc.csv",channel_qc)
    write_csv(out/"reference_metrics.csv",rows)
    write_csv(out/"reference_diagnostics.csv",qc)
    write_csv(out/"epoch_threshold_grid.csv",threshold)
    (out/"run.json").write_text(json.dumps(dict(subject=subject,reference="original unknown; compare recorded EEG scalp mean excluding auxiliary channels, and implicit zero variant",
       scalp_channels=common,auxiliary=aux_by_condition,reference_flat_excluded=excluded,rms_review_flags=advisory,
       sampling_hz=FS,filter_hz=[.1,30],segment_starts_s=starts,epoch_s=5,
       p2p_thresholds_uv=THRESHOLDS,status="sensitivity only, thresholds not rejection decisions"),indent=2))
    # Cache preprocessed segment for repeatable AutoReject review; local only.
    np.savez_compressed(out/"full_scalp_segments.npz",channels=np.array(common),**{f"{v}_{c}":a for v,by in all_scalp.items() for c,a in by.items()})
    plot_trace_check(out,signals)
    print(f"Reference review saved {len(rows)} rows; {len(excluded)} flat channels; advisory flags {advisory}",flush=True)
    if run_autoreject:
        from autoreject_review import review
        review(out/"full_scalp_segments.npz",out/"autoreject")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--subject",default="1010")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--autoreject",action="store_true")
    a=p.parse_args()
    run(a.data_root,a.subject,a.out,a.autoreject)
