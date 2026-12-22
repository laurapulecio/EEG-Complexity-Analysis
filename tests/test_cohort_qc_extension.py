"""Coverage tests for the quality-only extension; no real EEG required."""
import csv
import hashlib
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
from eegstudy.artifact_qc import common_interval, independent_intervals
from eegstudy.config import CONDITIONS

ROOT=Path(__file__).resolve().parents[1]

class IndependentWindowTests(unittest.TestCase):
    def test_equal_duration_different_starts(self):
        masks=[[1,1,1,1,0,0,0,0],[0,0,1,1,1,1,0,0],[0,0,0,0,1,1,1,1]]
        self.assertIsNone(common_interval(masks,4))
        self.assertEqual(independent_intervals(masks,4),[(0,4),(2,6),(4,8)])
        self.assertIsNone(independent_intervals(masks,5))
    def test_tie_earlier(self):
        self.assertEqual(independent_intervals([[1,1,0,0,1,1]],2),[(0,2)])

@unittest.skipUnless(importlib.util.find_spec("mne"),"MNE unavailable")
class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0,str(ROOT/"scripts"))
        import cohort_qc_extension as ext
        import summarize_cohort_qc as sm
        cls.ext=ext;cls.sm=sm
    @classmethod
    def tearDownClass(cls):
        sys.path.remove(str(ROOT/"scripts"))
    def test_verify_manifest_and_corruption(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);manifest=root/"manifest.csv"
            rows=[]
            for c in CONDITIONS:
                for s in (".eeg",".vhdr",".vmrk"):
                    rel=f"sub-1055/eeg/{c}{s}";p=root/rel;p.parent.mkdir(exist_ok=True,parents=True)
                    b=(c+s).encode();p.write_bytes(b)
                    rows.append(dict(subject="1055",condition=c,path=rel,size_bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
            with manifest.open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
            self.assertEqual(sum(r["verified"] for r in self.ext.verify_subject(root,manifest,"1055")),9)
            p=root/rows[0]["path"];p.write_bytes(b"x"*rows[0]["size_bytes"])
            self.assertEqual(sum(r["verified"] for r in self.ext.verify_subject(root,manifest,"1055")),8)
    def test_training_feasibility_and_missing_model(self):
        masks={c:np.ones(12,dtype=bool) for c in CONDITIONS}
        masks["EC"][6:]=False
        f=self.ext.training_feasibility(masks)
        self.assertTrue(f[0]["fit_feasible"])
        self.assertFalse(f[0]["all_conditions_testable"])
        self.assertFalse(f[1]["fit_feasible"])
        self.assertTrue(f[2]["fit_feasible"])
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"matched_windows.csv"
            self.assertEqual(self.sm.available_window(p,20),("not_run",None))
            p.write_text("policy,duration_s,available,start_relative_s,end_relative_s\nguarded_ok,20,False,,\n")
            self.assertEqual(self.sm.available_window(p,20),("unavailable",None))
            p.write_text("policy,duration_s,available,start_relative_s,end_relative_s\nguarded_ok,20,True,5,25\n")
            with self.assertRaises(ValueError):self.sm.available_window(p,20)

if __name__=="__main__":unittest.main()
