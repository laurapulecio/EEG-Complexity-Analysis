"""Audit original manuscript result tables against normalized historical band CSV."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from eegstudy.historical_reconciliation import manuscript_band_rows,compare_band_rows

def run(manuscript,workbook,out):
    if out.exists():raise FileExistsError("Choose a new output directory")
    with workbook.open(newline="") as f:source=list(csv.DictReader(f))
    rows=compare_band_rows(manuscript_band_rows(manuscript.read_text()),source)
    if len(rows)!=600:raise ValueError("Expected complete historical 600-cell band table")
    bad=[r for r in rows if r["discrepancy"]]
    out.mkdir(parents=True)
    for name,values in (("all_comparisons.csv",rows),("discrepancies.csv",bad)):
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(values)
    counts=Counter(r["subject"] for r in bad)
    summary=dict(compared=len(rows),tolerance=.0001,discrepancies=len(bad),within_tolerance=len(rows)-len(bad),
                 discrepancies_by_subject=dict(sorted(counts.items())),
                 largest_absolute_difference=max(abs(r["manuscript_minus_workbook"]) for r in rows),
                 policy="keep both sources; normalized workbook canonical for historical export only, not validated signal truth")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manuscript",required=True,type=Path);p.add_argument("--workbook-csv",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();run(a.manuscript,a.workbook_csv,a.out)
