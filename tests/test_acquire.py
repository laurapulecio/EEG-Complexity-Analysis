"""Tests for the standalone, hash-pinned source acquisition script."""
import csv
import hashlib
import importlib.util
import io
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("acquire_data", ROOT/"scripts/acquire_data.py")
acq = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acq)

class AcquisitionTests(unittest.TestCase):
    def setUp(self):
        self.payload = b"synthetic test data"
        self.entry = dict(subject="1010", condition="EO", path="sub-1010/eeg/example.eeg",
                          size_bytes=len(self.payload), sha256=hashlib.sha256(self.payload).hexdigest())

    def test_manifest_covers_cohort(self):
        rows = acq.read_manifest(ROOT/"data/source_manifest.csv")
        self.assertEqual(len(rows), 90)
        groups = {}
        for row in rows:
            groups.setdefault((row["subject"], row["condition"]), set()).add(Path(row["path"]).suffix)
        self.assertEqual(len(groups), 30)
        self.assertTrue(all(s == {".vhdr", ".vmrk", ".eeg"} for s in groups.values()))

    def test_valid_download_and_reuse(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(acq.acquire(d, self.entry, opener=lambda *a, **kw: io.BytesIO(self.payload)),
                             "downloaded and verified")
            self.assertEqual(acq.verify(Path(d)/self.entry["path"], self.entry), (True, "verified"))
            self.assertEqual(acq.acquire(d, self.entry, opener=lambda *a, **kw: self.fail("must not download twice")),
                             "verified")

    def test_corrupt_download_never_materializes(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                acq.acquire(d, self.entry, opener=lambda *a, **kw: io.BytesIO(b"x"*len(self.payload)))
            self.assertFalse((Path(d)/self.entry["path"]).exists())
            self.assertFalse(list(Path(d).rglob("*.part")))

    def test_corrupt_existing_file_not_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/self.entry["path"]
            p.parent.mkdir(parents=True)
            p.write_bytes(b"x"*len(self.payload))
            with self.assertRaises(ValueError):
                acq.acquire(d, self.entry, opener=lambda *a, **kw: self.fail("must not replace file"))
            self.assertEqual(p.read_bytes(), b"x"*len(self.payload))

if __name__ == "__main__":
    unittest.main()
