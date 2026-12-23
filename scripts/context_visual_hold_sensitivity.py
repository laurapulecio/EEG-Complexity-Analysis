"""Conservatively overlay explicit visual review holds; never change primary masks."""
import argparse
from pathlib import Path

import pandas as pd

from eegstudy.config import CONDITIONS
from eegstudy.awake_context import nearest_window


def overlay(root, table, out):
    holds=pd.read_csv(table,dtype={"subject":str})
    rows=[]
    for (sub,reference),h in holds.groupby(["subject","reference"]):
        e=pd.read_csv(root/f"sub-{sub}"/"epoch_qc.csv",dtype={"subject":str})
        e=e[e.reference==reference].copy()
        e["added_hold"]=False
        for v in h.itertuples():
            loc=(e.condition==v.condition)&(e.start_s==v.start_s)
            if loc.sum()!=1 or v.decision!="hold_review":raise ValueError("Unmatched review hold")
            e.loc[loc,"added_hold"]=True
        for policy,col in (("expanded","guarded"),("buffer_outside_awake","strict")):
            for duration in (20,30,60):
                row=dict(subject=sub,reference=reference,policy=policy,duration_s=duration,
                         scope="visual hold overlay only; any reselected intervals unreviewed")
                okay=True
                for cond in CONDITIONS:
                    a=e[e.condition==cond].sort_values("center_relative_epoch").reset_index(drop=True)
                    j=nearest_window(a[col]&~a.added_hold,a.center_relative_epoch,duration//5)
                    row[f"{cond}_start_s"]=None if j is None else float(a.start_s.iloc[j])
                    okay &= j is not None
                row["all_conditions_available"]=okay
                rows.append(row)
    if out.exists():raise FileExistsError(out)
    pd.DataFrame(rows).to_csv(out,index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--holds",type=Path,default=Path("docs/AWAKE_CONTEXT_REVIEW_HOLDS.csv"))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    overlay(a.root,a.holds,a.out)
