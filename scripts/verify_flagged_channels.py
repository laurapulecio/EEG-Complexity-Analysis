"""Check original unfiltered samples at every pre-reference technical flag."""
import argparse
import json
from pathlib import Path
import mne
import numpy as np
from eegstudy.config import CONDITIONS
from eegstudy.io import find_recording, validate_triplet
from reference_review import write_csv

def run(root,qc_root,out):
    out=Path(out)
    if out.exists(): raise ValueError("Use a fresh output file")
    rows=[]
    for sub in sorted(Path(qc_root).glob("sub-*")):
        meta=json.loads((sub/"run.json").read_text())
        if not meta["reference_excluded"]: continue
        for c in CONDITIONS:
            header=find_recording(root,meta["subject"],c)
            validate_triplet(header)
            raw=mne.io.read_raw_brainvision(str(header),preload=False,verbose="ERROR")
            fs=raw.info["sfreq"]
            a=round(meta["segment_starts_s"][c]*fs)
            b=a+round(meta["segment_duration_s"]*fs)
            for ch in meta["reference_excluded"]:
                y=raw.get_data(picks=[ch],start=a,stop=b)[0]*1e6
                rows.append(dict(subject=meta["subject"],condition=c,channel=ch,
                     raw_std_uv=float(y.std()),raw_ptp_uv=float(np.ptp(y)),
                     raw_min_uv=float(y.min()),raw_max_uv=float(y.max())))
    if not rows:
        print("No technically flagged channels to verify")
        return
    out.parent.mkdir(parents=True,exist_ok=True)
    write_csv(out,rows)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--data-root",required=True,type=Path)
    p.add_argument("--qc-root",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();run(a.data_root,a.qc_root,a.out)
