import unittest
import numpy as np

from eegstudy.epochwise_wavelets import dwt_epoch, cwt_epoch, supported_core
from eegstudy.time_frequency import morlet_intensity, dwt_core_margin, dyadic_reconstructions


class EpochwiseWaveletTests(unittest.TestCase):
    def test_dwt_reconstruction_bounds_and_core(self):
        t=np.arange(1250)/250
        x=1e-6*np.sin(2*np.pi*10*t)
        d,err=dwt_epoch(x,level=6)
        self.assertLess(err,1e-13)
        self.assertEqual(set(d),{"A6","D6","D5","D4","D3","D2","D1"})
        self.assertEqual(d["D4"].low_hz,7.8125)
        self.assertEqual(d["D4"].high_hz,15.625)
        self.assertEqual(d["D6"].core_samples,494)
        self.assertEqual(dwt_epoch(x,level=5)[0]["D4"].core_samples,878)
        with self.assertRaises(ValueError):dwt_epoch(x,level=7)
    def test_cwt_support_and_tone(self):
        t=np.arange(1250)/250
        f,_,m=cwt_epoch(2e-6*np.sin(2*np.pi*10*t))
        r=m[3]
        self.assertTrue(np.isnan(r["mean"][0]))
        self.assertFalse(r["supported"][0])
        self.assertTrue(r["supported"][np.where(f==2.)[0][0]])
        self.assertTrue(np.isnan(r["time_mean"][0]).all())
        self.assertLess(abs(f[np.nanargmax(r["mean"])]-10.),1.2)
        self.assertTrue((r["core_cycles"][r["supported"]]>=2).all())
        self.assertTrue((m[2]["supported"]|~m[3]["supported"]).all())
    def test_cycles_require_two_interior_cycles(self):
        m=np.ones((2,100),bool)
        v,n,c,ok=supported_core([1.,10.],m,250)
        np.testing.assert_array_equal(ok,[False,True])
        self.assertFalse(v[0].any())
    def test_fail_on_short_epoch(self):
        with self.assertRaises(ValueError):cwt_epoch(np.ones(100))
        with self.assertRaises(ValueError):dwt_epoch(np.ones(100))

    def test_reject_invalid_sampling_inputs(self):
        x=np.ones(1250)
        for fs in (0., -250., np.inf, np.nan):
            for estimator in (dwt_epoch,cwt_epoch):
                with self.subTest(fs=fs, estimator=estimator.__name__):
                    with self.assertRaises(ValueError):estimator(x,fs=fs)
        for fs in (np.nan,0.,np.inf):
            with self.assertRaises(ValueError):dyadic_reconstructions(x,fs)
            with self.assertRaises(ValueError):morlet_intensity(x,fs)
        for level in (0,-1,2.5):
            with self.assertRaises(ValueError):dwt_core_margin(level)

    def test_reject_invalid_support_and_time_bins(self):
        x=np.ones(1250);m=np.ones((2,100),bool)
        for f in ([],[1.,np.nan],[1.,0.],[1.,125.]):
            with self.assertRaises(ValueError):supported_core(f,m,250)
        for grid in ([],[np.nan]):
            with self.assertRaises(ValueError):morlet_intensity(x,250,grid)
        for bin_seconds in (np.nan,np.inf,0.,.101):
            with self.assertRaises(ValueError):cwt_epoch(x,bin_seconds=bin_seconds)

if __name__=="__main__":unittest.main()
