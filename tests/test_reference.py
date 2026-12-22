import unittest
import numpy as np
from eegstudy.reference import recorded_average_reference, contiguous_epochs, longest_clean_run
class ReferenceTests(unittest.TestCase):
    def test_referencing_mean_and_differentials(self):
        rng=np.random.default_rng(3); x=rng.normal(size=(5,400))
        y=recorded_average_reference(x)
        self.assertTrue(np.allclose(y.mean(axis=0),0))
        self.assertTrue(np.allclose(x[0]-x[1],y[0]-y[1]))
        implicit=recorded_average_reference(x,implicit_zero=True)
        self.assertTrue(np.allclose(implicit, x-x.sum(axis=0)/6))
        z=recorded_average_reference(x,include=[1,1,1,1,0])
        self.assertTrue(np.allclose(z[:4].mean(axis=0),0))
    def test_contiguous_epochs_and_runs(self):
        x=np.arange(102).reshape(2,51); e=contiguous_epochs(x,2,5)
        self.assertTrue(np.array_equal(e[1],x[:,10:20]))
        self.assertEqual(e.shape,(5,2,10))
        self.assertEqual(longest_clean_run([True,False,True,True,False]),2)
        self.assertEqual(longest_clean_run([False,False]),0)
    def test_invalid_ref(self):
        with self.assertRaises(ValueError): recorded_average_reference(np.ones((2,5)),include=[True,False])
