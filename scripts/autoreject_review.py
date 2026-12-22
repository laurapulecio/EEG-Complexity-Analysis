"""Exploratory balanced-epoch AutoReject check, never stitches into continuous EEG."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import mne
from autoreject import AutoReject
from sklearn.model_selection import PredefinedSplit
from eegstudy.config import CHANNELS, CONDITIONS
from eegstudy.reference import contiguous_epochs, longest_clean_run

def review(cache,out):
    cache,out=Path(cache),Path(out)
    if out.exists(): raise ValueError("Use a fresh output directory")
    with np.load(cache,allow_pickle=False) as data:
        names=list(map(str,data["channels"]))
        meta=json.loads((cache.parent/"run.json").read_text())
        flat=set(meta.get("reference_excluded",meta.get("reference_flat_excluded",[])))
        names=[c for c in names if c not in flat]
        indices=[list(map(str,data["channels"])).index(c) for c in names]
        # Use the recorded-scalp average plus EOG variant only as a pilot candidate.
        blocks=[contiguous_epochs(data[f"recorded_average_eog_{c}"][indices],250.) for c in CONDITIONS]
    if len({a.shape for a in blocks})!=1:
        raise ValueError("Expected equal count/length in every condition")
    n=len(blocks[0]); fs=250.
    x=np.concatenate(blocks)
    info=mne.create_info(names,fs,ch_types="eeg")
    info.set_montage(mne.channels.make_standard_montage("standard_1005"),on_missing="raise")
    codes=np.repeat(np.arange(1,len(CONDITIONS)+1),n)
    events=np.column_stack([np.arange(len(x))*x.shape[2],np.zeros(len(x),int),codes])
    epochs=mne.EpochsArray(x,info,events=events,event_id={c:i+1 for i,c in enumerate(CONDITIONS)},
                           tmin=0,baseline=None,verbose="ERROR")
    # Three balanced blocks: each fold holds four consecutive epochs per condition.
    fold=np.tile(np.arange(n)*3//n,len(CONDITIONS))
    ar=AutoReject(n_interpolate=[1,4],consensus=[.1,.2,.3],cv=PredefinedSplit(fold),
                  picks="eeg",thresh_method="random_search",random_state=42,n_jobs=1,verbose=False)
    ar.fit(epochs)
    log=ar.get_reject_log(epochs)
    rows=[]
    target=[names.index(c) for c in CHANNELS]
    for i,c in enumerate(CONDITIONS):
        s=slice(i*n,(i+1)*n)
        bad=log.bad_epochs[s]
        labels=log.labels[s]
        clean_target=~bad & np.all(labels[:,target]==0,axis=1)
        for j in range(n):
            rows.append(dict(condition=c,epoch=j,start_s=j*5,stop_s=(j+1)*5,
                rejected=bool(bad[j]),interpolated_channels=int(np.sum(labels[j]==2)),
                flagged_channels=int(np.sum(labels[j]>0)),target_unmodified=bool(clean_target[j])))
        print(f"{c}: rejected={bad.sum()}/{n}, target unmodified={clean_target.sum()}/{n}, longest unmodified={5*longest_clean_run(clean_target)} s",flush=True)
    out.mkdir(parents=True)
    with (out/"epoch_decisions.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/"parameters.json").write_text(json.dumps(dict(
      status="exploratory in-sample rejection log; no proof that accepted epochs are clean",
      input="recorded average + EOG regression; balanced 12 epochs per condition; no continuous reconstruction",
      random_state=42,grid=dict(n_interpolate=[1,4],consensus=[.1,.2,.3]),
      learned_consensus={k:float(v) for k,v in ar.consensus_.items()},
      learned_n_interpolate={k:int(v) for k,v in ar.n_interpolate_.items()},
      thresholds_volts={k:float(v) for k,v in ar.threshes_.items()}),indent=2))
    print(f"Saved {out}",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();review(a.cache,a.out)
