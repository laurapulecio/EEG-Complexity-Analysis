import unittest
import numpy as np

from eegstudy.epochwise_wavelets import dwt_epoch, cwt_epoch, supported_core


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

if __name__=="__main__":unittest.main()
