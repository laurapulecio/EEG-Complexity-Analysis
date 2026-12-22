"""Read identical pilot segments from verified BrainVision data, before ocular regression."""
import argparse,json
from pathlib import Path
import numpy as np
from eegstudy.config import CONDITIONS
from eegstudy.io import find_recording
from reference_review import full_segment

def run(data_root,pilot_root,subjects,out):
    for sub in subjects:
        p=pilot_root/f"sub-{sub}";dest=out/f"sub-{sub}"
        if dest.exists():raise ValueError("Use fresh output")
        meta=json.loads((p/"run.json").read_text());names=None;arr={};auxs={}
        for c in CONDITIONS:
            n,x,eog,start,aux=full_segment(find_recording(data_root,sub,c),return_aux=True)
            if names is not None and n!=names:raise ValueError("Inconsistent scalp montage")
            if abs(start-meta["segment_starts_s"][c])>1e-6:raise ValueError("Unexpected window alignment")
            names=n;arr[f"eeg_{c}"]=x;arr[f"eog_{c}"]=eog;auxs[c]=aux
            print(f"{sub} {c}: prepared",flush=True)
        dest.mkdir(parents=True)
        np.savez_compressed(dest/"pre_ica.npz",channels=np.array(names),**arr)
        (dest/"run.json").write_text(json.dumps(dict(subject=sub,sampling_hz=250.,segment_starts_s=meta["segment_starts_s"],
            segment_duration_s=60,auxiliaries_by_condition=auxs,source="verified BrainVision; FIR .1–30 Hz; no ICA or ocular regression"),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",required=True,type=Path);p.add_argument("--pilot-root",required=True,type=Path)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();run(a.data_root,a.pilot_root,a.subjects,a.out)
