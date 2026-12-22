import unittest
import numpy as np
from eegstudy.ordinal import permutation_entropy

class OrdinalTests(unittest.TestCase):
    def test_monotonic(self):
        y=permutation_entropy(np.arange(500),4,1)
        self.assertAlmostEqual(y.normalized,0);self.assertEqual(y.observed_orders,1)
    def test_scale_shift_and_reverse(self):
        x=np.random.default_rng(42).normal(size=3000)
        a=permutation_entropy(x,4,5)
        self.assertAlmostEqual(a.normalized,permutation_entropy(7*x+13,4,5).normalized)
        self.assertAlmostEqual(a.normalized,permutation_entropy(-x,4,5).normalized)
    def test_shuffle_same_amplitude_different_temporal_entropy(self):
        x=np.sin(np.linspace(0,40*np.pi,5000))
        p=np.random.default_rng(4).permutation(x)
        self.assertGreater(permutation_entropy(p,4,5).normalized,permutation_entropy(x,4,5).normalized+.4)
    def test_ties_and_insufficient_samples(self):
        with self.assertRaises(ValueError):permutation_entropy(np.zeros(1000),4,5)
        with self.assertRaises(ValueError):permutation_entropy(np.arange(20.),5,2)
        x=np.arange(500,dtype=float);x[200:210]=x[200]
        self.assertGreater(permutation_entropy(x,3,1).tie_fraction,0)
if __name__=="__main__":unittest.main()
