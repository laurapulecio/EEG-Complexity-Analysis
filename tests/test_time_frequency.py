import importlib.util
import unittest
import numpy as np
from eegstudy.time_frequency import welch_density,integrate_density,spectral_band_powers,dyadic_reconstructions,dwt_core_margin,morlet_intensity

class SpectralTests(unittest.TestCase):
    def test_welch_known_power_and_resolution(self):
        t=np.arange(5000)/250;x=10e-6*np.sin(2*np.pi*10*t)
        f,p,k=welch_density(x,250,4)
        self.assertAlmostEqual(f[1]-f[0],.25)
        self.assertEqual(k,9)
        self.assertAlmostEqual(integrate_density(f,p,8,12)*1e12,50,places=6)
        self.assertEqual(f[np.argmax(p)],10)
    def test_band_edges_and_gap(self):
        f=np.arange(0,31,.2);p=np.ones_like(f)
        b=spectral_band_powers(f,p)
        self.assertAlmostEqual(b["broadband"][0],29.5)
        self.assertAlmostEqual(b["gap_12_13"][0],1.)
        self.assertAlmostEqual(sum(v[1] for k,v in b.items() if k!="broadband"),1.)
        self.assertAlmostEqual(integrate_density(f,p,.53,4.04),3.51)
    @unittest.skipUnless(importlib.util.find_spec("pywt"),"PyWavelets unavailable")
    def test_exact_dwt_reconstruction(self):
        x=np.random.default_rng(42).normal(size=5000)
        d=dyadic_reconstructions(x,250,8)
        np.testing.assert_allclose(sum(v[2] for v in d.values()),x,atol=1e-13)
        self.assertEqual(d["D4"][:2],(7.8125,15.625))
        self.assertEqual(d["D8"][:2],(.48828125,.9765625))
        self.assertEqual(d["A8"][:2],(0.,.48828125))
        self.assertLess(2*dwt_core_margin(),len(x))
    @unittest.skipUnless(importlib.util.find_spec("pywt"),"PyWavelets unavailable")
    def test_morlet_frequency_and_boundary(self):
        t=np.arange(5000)/250;x=np.sin(2*np.pi*10*t)
        f,s,p,m=morlet_intensity(x,250,np.array([.5,5.,8.,10.,12.,20.]))
        self.assertEqual(f[np.argmax([p[i,m[3][i]].mean() for i in range(len(f))])],10.)
        self.assertTrue(np.all(m[3]<=m[2]))
        self.assertLess(m[3][0].sum(),m[3][-1].sum())
        self.assertGreater(m[3][0].sum(),0)
if __name__=="__main__":unittest.main()
