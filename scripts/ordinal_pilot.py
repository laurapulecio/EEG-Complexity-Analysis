"""Pilot ordinal entropy on matched guarded excerpts only; no group inference."""
import argparse,json
from pathlib import Path
import numpy as np
from eegstudy.config import CONDITIONS,CHANNELS
from eegstudy.ordinal import permutation_entropy
from reference_review import write_csv

EMBEDDINGS=(3,4,5)
DELAYS=(1,5,10)

def run(root,out,subjects,duration=20):
    if out.exists():raise ValueError("Use fresh output")
    out.mkdir(parents=True)
    status=[];rows=[]
    for subject in subjects:
        p=root/f"sub-{subject}"/f"guarded_candidate_{duration}s.npz"
        status.append(dict(subject=subject,duration_s=duration,status="guarded pilot candidate" if p.exists() else "no guarded matched window; not analyzed"))
        if not p.exists():continue
        with np.load(p,allow_pickle=False) as f:
            if list(f["channels"])!=list(CHANNELS):raise ValueError("Unexpected target order")
            for c in CONDITIONS:
                a=f[c]
                if a.shape!=(len(CHANNELS),duration*250):raise ValueError("Expected continuous fixed-duration target array")
                for i,ch in enumerate(CHANNELS):
                    for m in EMBEDDINGS:
                        for delay in DELAYS:
                            z=permutation_entropy(a[i],m,delay)
                            rows.append(dict(subject=subject,condition=c,channel=ch,duration_s=duration,embedding=m,
                              delay_samples=delay,delay_ms=delay*4,entropy_bits=z.bits,normalized_entropy=z.normalized,
                              untied_patterns=z.patterns,tie_fraction=z.tie_fraction,observed_orders=z.observed_orders,
                              tie_advisory=z.tie_fraction>.05))
    write_csv(out/"availability.csv",status)
    if rows:write_csv(out/"ordinal_entropy.csv",rows)
    (out/"run.json").write_text(json.dumps(dict(status="pilot sensitivity, no final EEG or clinical conclusion",duration_s=duration,
        sampling_hz=250,embeddings=EMBEDDINGS,delays_samples=DELAYS,illustrative_primary=[4,5],
        ties="discard tied vectors, report tie rate, flag >5%; require >=5*m! untied vectors (heuristic)",
        missing="do not substitute a different duration, method, subject, or stitched interval"),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--subjects",nargs="+",required=True);p.add_argument("--duration",type=int,choices=[20,30],default=20)
    a=p.parse_args();run(a.root,a.out,a.subjects,a.duration)
