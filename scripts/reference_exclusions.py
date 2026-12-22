"""Inspect flagged channels, reference exclusions, and out-of-block EOG sensitivity."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import mne
from eegstudy.artifacts import blocked_holdout, fit_eog_regression
from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.io import find_recording, validate_triplet
from eegstudy.metrics import pooled_histogram_edges, shannon_entropy
from eegstudy.reference import recorded_average_reference, contiguous_epochs, longest_clean_run
from reference_review import VARIANTS, write_csv

def run(root,cache,out):
    cache,out=Path(cache),Path(out)
    if out.exists(): raise ValueError("Use a fresh output directory")
    meta=json.loads((cache.parent/"run.json").read_text())
    fs=meta["sampling_hz"]; subject=meta["subject"]
    if subject!="1010": raise ValueError("CP1 sensitivity is specific to pilot subject 1010")
    with np.load(cache,allow_pickle=False) as f:
        names=list(map(str,f["channels"])); target=[names.index(c) for c in CHANNELS]
        raw_scalp={c:f[f"filter_only_{c}"] for c in CONDITIONS}
        edges={ch:pooled_histogram_edges([f[f"{v}_{c}"][i] for v in VARIANTS for c in CONDITIONS])
               for ch,i in zip(CHANNELS,target)}
    flat=set(meta["reference_flat_excluded"]); advisory=set(meta["rms_review_flags"])
    exclusions={"technical_flat_only":flat,"exclude_CP1":flat|{"CP1"},
                "exclude_all_advisory":flat|advisory}
    flags=[]; held=[]; metrics=[]
    for c,x in raw_scalp.items():
        h=find_recording(root,subject,c); validate_triplet(h)
        raw=mne.io.read_raw_brainvision(str(h),preload=False,verbose="ERROR")
        raw_fs=raw.info["sfreq"]; a=round(meta["segment_starts_s"][c]*raw_fs)
        b=a+round(x.shape[1]/fs*raw_fs)
        # Unfiltered electrode comparison on the exact window.
        for ch in sorted(advisory|{"CP1","CP2","CP3","CPz","C1","P1"}):
            y=raw.get_data(picks=[ch],start=a,stop=b)[0]*1e6
            flags.append(dict(condition=c,channel=ch,raw_std_uv=float(np.std(y)),raw_p2p_uv=float(np.ptp(y)),
                      filtered_std_uv=float(np.std(x[names.index(ch)])*1e6)))
        raw.set_channel_types({"VEOG":"eog","HEOG":"eog"},verbose="ERROR")
        raw.pick(["VEOG","HEOG"]).reorder_channels(["VEOG","HEOG"]).load_data(verbose="ERROR")
        raw.filter(.1,30.,picks=["VEOG","HEOG"],method="fir",fir_design="firwin",n_jobs=1,verbose="ERROR").resample(fs,n_jobs=1,verbose="ERROR")
        start=round(meta["segment_starts_s"][c]*fs)
        eog=raw.get_data(start=start,stop=start+x.shape[1])
        for label,excluded in exclusions.items():
            use=[ch not in excluded for ch in names]
            avg=recorded_average_reference(x,include=use)
            corrected=fit_eog_regression(avg,eog).apply(avg,eog)
            x5=corrected[target]
            for row in blocked_holdout(avg[target],eog):
                held.append(dict(condition=c,reference=label,**row))
            e=contiguous_epochs(corrected,fs)
            ptp=np.ptp(e,axis=2)*1e6
            good=np.all(ptp[:,target]<=150,axis=1)
            metrics.append(dict(condition=c,reference=label,n_reference_channels=sum(use),
                mean_joint_entropy_bits=float(np.mean([shannon_entropy(x5[i],edges[ch]) for i,ch in enumerate(CHANNELS)])),
                target_rms_uv=float(np.sqrt(np.mean(x5*x5))*1e6),
                target_clean_epochs_150uv=int(good.sum()),longest_target_contiguous_s=5*longest_clean_run(good)))
    out.mkdir(parents=True)
    write_csv(out/"raw_flagged_channels.csv",flags); write_csv(out/"holdout.csv",held); write_csv(out/"exclusion_sensitivity.csv",metrics)
    (out/"parameters.json").write_text(json.dumps({"subject":subject,"exclusions":{k:sorted(v) for k,v in exclusions.items()},
        "status":"sensitivity only; exclusion rules not approved for cohort"},indent=2))
    print(f"Saved {out}",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();run(a.data_root,a.cache,a.out)
