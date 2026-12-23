"""Export compact non-waveform QC aggregates; retain blocked cases explicitly."""
import argparse
from pathlib import Path

import pandas as pd

from eegstudy.config import SUBJECTS, CONDITIONS
from eegstudy.awake_context import centered_epoch_budget


def summarize(root,out):
    out.mkdir(parents=True,exist_ok=False)
    tables={}
    for name in ("status","condition_qc","intervals","verification"):
        pieces=[]
        for sub in SUBJECTS:
            p=root/f"sub-{sub}"/f"{name}.csv"
            if p.exists():pieces.append(pd.read_csv(p,dtype={"subject":str}))
            elif name=="status":pieces.append(pd.DataFrame([{"subject":sub,"status":"not_run_or_error"}]))
        if pieces:
            tables[name]=pd.concat(pieces,ignore_index=True)
            tables[name].to_csv(out/f"{name}.csv",index=False)
    # Spectral-only feasibility: a fixed budget of distinct accepted epochs;
    # do not join waveform samples or claim a contiguous duration.
    spectral=[]
    valid=tables["status"][tables["status"].status=="complete: exploratory QC only"]
    for r in valid.itertuples():
        e=pd.read_csv(root/f"sub-{r.subject}"/"epoch_qc.csv",dtype={"subject":str})
        e=e[e.reference==r.reference]
        for policy,column in (("expanded","guarded"),("buffer_outside_awake","strict")):
            for budget in (4,6):
                row=dict(subject=r.subject,reference=r.reference,policy=policy,epoch_budget=budget,cumulative_seconds=5*budget)
                all_ok=True
                for cond in CONDITIONS:
                    a=e[e.condition==cond].sort_values("center_relative_epoch").reset_index(drop=True)
                    ix=centered_epoch_budget(a[column],a.center_relative_epoch,budget)
                    row[f"{cond}_eligible_epochs"]=int(a[column].sum())
                    row[f"{cond}_selected_epoch_starts_s"]="" if ix is None else ";".join(map(str,a.start_s.iloc[ix].tolist()))
                    row[f"{cond}_available"]=ix is not None
                    all_ok &= ix is not None
                row["all_conditions_available"]=all_ok
                spectral.append(row)
    if spectral:
        spec=pd.DataFrame(spectral)
        spec.to_csv(out/"epochwise_spectral_feasibility.csv",index=False)
        print(spec.groupby(["reference","policy","epoch_budget"]).all_conditions_available.agg(["sum","count"]).to_string())
    print(tables["status"].to_string(index=False))
    if "intervals" in tables:
        x=tables["intervals"]
        print(x.groupby(["reference","policy","duration_s"]).all_conditions_available.agg(["sum","count"]).to_string())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    summarize(a.root,a.out)
