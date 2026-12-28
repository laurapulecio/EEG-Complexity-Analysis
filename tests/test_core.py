import csv
import tempfile
import unittest
from pathlib import Path
import numpy as np
from eegstudy.config import CHANNELS, CONDITIONS, SUBJECTS
from eegstudy.io import find_recording, recording_stem, validate_triplet
from eegstudy.metrics import shannon_entropy, pooled_histogram_edges, hurst_rs, dfa
from eegstudy.spectral import power_spectrum, bandpass
from eegstudy.pipeline import analyze_segments
from eegstudy.historical import export_historical

ROOT = Path(__file__).resolve().parents[1]

class CoreTests(unittest.TestCase):
    def test_entropy_known_distribution(self):
        self.assertAlmostEqual(shannon_entropy([0,0,1,1], [-0.5,0.5,1.5]), 1)
        self.assertAlmostEqual(shannon_entropy([0,0,0,0], [-0.5,0.5,1.5]), 0)

    def test_shared_bins_and_no_clipping(self):
        edges = pooled_histogram_edges([[0,1], [2,3]], 10)
        self.assertEqual((edges[0],edges[-1]), (0,3))
        with self.assertRaises(ValueError):
            shannon_entropy([5], edges)

    def test_scaling_white_noise(self):
        x = np.random.default_rng(1).normal(size=30000)
        for est in (hurst_rs(x), dfa(x)):
            self.assertTrue(0.4 < est.exponent < 0.65, est)
            self.assertGreater(est.r_squared, 0.95)

    def test_psd_and_bandpass(self):
        fs=250
        t=np.arange(5000)/fs
        x=np.sin(2*np.pi*10*t)+0.8*np.sin(2*np.pi*22*t)
        f,p=power_spectrum(x,fs)
        self.assertAlmostEqual(f[np.argmax(p)],10,places=5)
        y=bandpass(x,fs,8,12)
        self.assertGreater(np.corrcoef(y[250:-250],np.sin(2*np.pi*10*t)[250:-250])[0,1],0.98)

    def test_recording_names_exact(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for condition in CONDITIONS:
                (root/(recording_stem("1010",condition)+".vhdr")).touch()
            names=[find_recording(root,"1010",c).name for c in CONDITIONS]
            self.assertEqual(len(set(names)),3)
            duplicate=root/"nested"
            duplicate.mkdir()
            (duplicate/names[0]).touch()
            with self.assertRaises(ValueError):
                find_recording(root,"1010","EO")

    def test_validate_triplet(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            header=root/"a.vhdr"
            header.write_text("DataFile=a.eeg\nMarkerFile=a.vmrk\nNumberOfChannels=5\nSamplingInterval=200\nDataOrientation=MULTIPLEXED\nBinaryFormat=IEEE_FLOAT_32\n")
            (root/"a.vmrk").touch()
            (root/"a.eeg").write_bytes(bytes(100))
            self.assertEqual(validate_triplet(header)["samples"],5)
            (root/"a.eeg").write_bytes(bytes(101))
            with self.assertRaises(ValueError):
                validate_triplet(header)

    def test_synthetic_pipeline(self):
        rng=np.random.default_rng(7)
        segments={c:rng.normal(0,1e-6,(len(CHANNELS),15000)) for c in CONDITIONS}
        rows=analyze_segments("synthetic",segments,250)
        self.assertEqual(len(rows),75)
        self.assertTrue(all(np.isfinite(r["rs_slope"]) for r in rows))
        self.assertEqual(sum(r["amplitude_entropy_bits"] is not None for r in rows),15)

    def test_historical_csv_schema_and_completeness(self):
        from itertools import product
        from eegstudy.config import BANDS
        for name, bands in (("amplitude_entropy.csv", ["broadband"]),
                            ("global_hurst.csv", ["broadband"]),
                            ("band_hurst.csv", list(BANDS))):
            with (ROOT/"results/historical"/name).open() as f:
                rows = list(csv.DictReader(f))
            keys = [(r["subject"], r["condition"], r["channel"], r["band"]) for r in rows]
            expected = set(product(SUBJECTS, CONDITIONS, CHANNELS, bands))
            self.assertEqual(set(keys), expected)
            self.assertEqual(len(keys), len(expected))
            self.assertTrue(all(np.isfinite(float(r["value"])) for r in rows))

    def test_historical_export_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d); sentinel=out/"amplitude_entropy.csv"
            sentinel.write_text("original")
            with self.assertRaises(ValueError):
                export_historical(out/"missing_archive",out)
            self.assertEqual(sentinel.read_text(),"original")

    @unittest.skipUnless((ROOT/"archive/original_2025/entropy_table.xlsx").is_file(),
                         "Private original workbooks not included")
    def test_historical_csv_rebuild(self):
        with tempfile.TemporaryDirectory() as d:
            export_historical(ROOT/"archive/original_2025", Path(d))
            for name,count in (("amplitude_entropy.csv",150),("global_hurst.csv",150),("band_hurst.csv",600)):
                self.assertEqual((Path(d)/name).read_bytes(),(ROOT/"results/historical"/name).read_bytes())
                with (Path(d)/name).open() as f:
                    self.assertEqual(len(list(csv.DictReader(f))),count)

if __name__=="__main__":
    unittest.main()
