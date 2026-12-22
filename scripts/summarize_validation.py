"""Export descriptive participant-level pilot summaries; no inferential statistics."""
import argparse
import json
from pathlib import Path
import pandas as pd

def summarize(root,out):
    root,out=Path(root),Path(out)
    if out.exists(): raise ValueError("Use a fresh output directory")
    status=[]; entropy=[]; scaling=[]; ocular=[]; threshold=[]; ar=[]
    for sub in sorted(root.glob("sub-*")):
        state=json.loads((sub/"run.json").read_text())
        status.append(dict(subject=state["subject"],status=state["status"],
                           technical_exclusions=";".join(state["reference_excluded"]),
                           advisory=";".join(state["rms_advisory"])))
        if state["status"].startswith("blocked"): continue
        e=pd.read_csv(sub/"entropy_sensitivity.csv",dtype={"subject":str})
        s=pd.read_csv(sub/"scaling_sensitivity.csv",dtype={"subject":str})
        entropy.append(e.groupby(["subject","variant","condition","window","bins"],as_index=False)[
            ["amplitude_entropy_bits","standardized_entropy_bits"]].mean())
        scaling.append(s.groupby(["subject","variant","condition","window"],as_index=False)[
            ["rs_slope","rs_r2","dfa_slope","dfa_r2"]].mean())
        ocular.append(pd.read_csv(sub/"heldout.csv",dtype={"subject":str}))
        threshold.append(pd.read_csv(sub/"thresholds.csv",dtype={"subject":str,"target_mask":str,"scalp_mask":str}))
        path=sub/"autoreject/epoch_decisions.csv"
        if path.exists():
            x=pd.read_csv(path)
            for c,b in x.groupby("condition"):
                ar.append(dict(subject=state["subject"],condition=c,n_epochs=len(b),
                    rejected=int(b.rejected.sum()),target_unmodified=int(b.target_unmodified.sum())))
    if not status: raise ValueError("No subject outputs at input root")
    out.mkdir(parents=True)
    pd.DataFrame(status).to_csv(out/"status.csv",index=False)
    for name,blocks in (("entropy",entropy),("scaling",scaling),("heldout",ocular),("threshold",threshold)):
        if blocks: pd.concat(blocks,ignore_index=True).to_csv(out/(name+".csv"),index=False)
    if ar: pd.DataFrame(ar).to_csv(out/"autoreject.csv",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();summarize(a.root,a.out)
