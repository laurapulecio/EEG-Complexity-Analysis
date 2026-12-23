import unittest
import numpy as np
from eegstudy.epochwise_spectral import epochwise_density, band_rows

class EpochwiseSpectralTests(unittest.TestCase):
    def setUp(self):
        t=np.arange(1250)/250
        self.x=np.array([[4e-6*np.sin(2*np.pi*10*t)], [8e-6*np.sin(2*np.pi*10*t)]])
    def test_mean_linear_power_and_units(self):
        f,p,individual,n=epochwise_density(self.x,[0,4000])
        self.assertEqual(n,1)
        self.assertAlmostEqual(f[1]-f[0],.2)
        self.assertAlmostEqual(f[np.argmax(p[0])],10)
        np.testing.assert_allclose(p,individual.mean(axis=0))
        b=band_rows(f,p)[0]
        self.assertAlmostEqual(b['alpha'][0]*1e12,20.)
        self.assertAlmostEqual(b['alpha'][1],1.)
    def test_offsets_and_gaps_do_not_create_spectral_power(self):
        f,p,*_=epochwise_density(self.x,[0,4000])
        z=self.x.copy();z[0]+=2e-3;z[1]-=3e-3
        g,q,*_=epochwise_density(z,[1000,50000])
        np.testing.assert_array_equal(f,g)
        np.testing.assert_allclose(p,q,atol=1e-22)
    def test_invalid_overlaps_or_short_epochs(self):
        with self.assertRaises(ValueError):epochwise_density(self.x,[0,1249])
        with self.assertRaises(ValueError):epochwise_density(self.x[:,:,:1249],[0,4000])
        with self.assertRaises(ValueError):epochwise_density(self.x,[0,4000.1])
    def test_shorter_windows_and_gap(self):
        f,p,a,n=epochwise_density(self.x,[0,4000],window_s=2.)
        self.assertEqual(n,4)
        self.assertAlmostEqual(f[1]-f[0],.5)
        b=band_rows(f,p)[0]
        self.assertAlmostEqual(sum(v[1] for k,v in b.items() if k!='broadband'),1.)
    def test_relative_is_ratio_of_mean_powers(self):
        t=np.arange(1250)/250
        x=np.array([[2e-6*np.sin(2*np.pi*10*t)],[4e-6*np.sin(2*np.pi*6*t)]])
        f,p,*_=epochwise_density(x,[0,1250])
        self.assertAlmostEqual(band_rows(f,p)[0]['alpha'][1],.2)

if __name__=="__main__":unittest.main()
