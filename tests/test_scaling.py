import unittest
import numpy as np
from eegstudy.scaling import (log_fit,scale_grid,scaling_profile,higuchi_lengths,higuchi_fit,
                              phase_randomized,fractional_gaussian_noise,band_and_envelope)

class ScalingDiagnosticsTests(unittest.TestCase):
    def test_power_law_fit(self):
        s=np.arange(4,100)
        fit=log_fit(s,2*s**.7)
        self.assertAlmostEqual(fit.slope,.7)
        self.assertAlmostEqual(fit.r2,1.)
    def test_scaling_invariance_and_block_guard(self):
        x=np.random.default_rng(42).normal(size=3000);s=scale_grid(250,.25,2.)
        a,b,n,v=scaling_profile(x,s)
        aa,bb,_,_=scaling_profile(4*x+12,s)
        np.testing.assert_allclose(a,aa,rtol=1e-12)
        np.testing.assert_allclose(4*b,bb,rtol=1e-12)
        self.assertTrue((n>=5).all());np.testing.assert_array_equal(n,v)
        with self.assertRaises(ValueError): scaling_profile(x,[750,1000])
        with self.assertRaises(ValueError): scaling_profile(np.zeros(3000),s)
    def test_higuchi_normalization(self):
        x=np.arange(1024,dtype=float)
        k,l=higuchi_lengths(x,32)
        np.testing.assert_allclose(l,1023/k)
        self.assertAlmostEqual(higuchi_fit(k,l).slope,1.)
        k,l=higuchi_lengths(np.random.default_rng(72).normal(size=10000),32)
        self.assertAlmostEqual(higuchi_fit(k,l).slope,2.,delta=.04)
    def test_phase_preserves_fft(self):
        for n in (999,1000):
            x=np.random.default_rng(3).normal(size=n)
            p=phase_randomized(x,np.random.default_rng(15))
            np.testing.assert_allclose(abs(np.fft.rfft(p)),abs(np.fft.rfft(x)),atol=1e-10)
            self.assertLess(abs(np.corrcoef(x,p)[0,1]),.25)
    def test_fgn_covariance_and_scaling(self):
        rng=np.random.default_rng(301)
        for h in (.3,.5,.7):
            x=fractional_gaussian_noise(65536,h,rng)
            self.assertAlmostEqual(np.var(x),1,delta=.07)
            self.assertAlmostEqual(np.corrcoef(x[:-1],x[1:])[0,1],.5*(2**(2*h)-2),delta=.06)
            s=scale_grid(250,.25,4,12)
            _,d,_,_=scaling_profile(x,s)
            self.assertAlmostEqual(log_fit(s,d).slope,h,delta=.08)
    def test_fir_envelope_and_edge(self):
        t=np.arange(5000)/250
        b,e=band_and_envelope(np.sin(2*np.pi*10*t),250,8,12)
        self.assertGreater(np.corrcoef(b[1000:-1000],np.sin(2*np.pi*10*t[1000:-1000]))[0,1],.999)
        self.assertLess(np.std(e[1000:-1000])/np.mean(e[1000:-1000]),.001)
if __name__=="__main__": unittest.main()
