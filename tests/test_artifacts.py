import unittest
import numpy as np
from eegstudy.artifacts import fit_eog_regression, blocked_holdout

class EOGRegressionTests(unittest.TestCase):
    def test_recover_independent_signal_and_preserve_mean(self):
        rng=np.random.default_rng(19)
        n=6000
        eog=rng.normal(size=(2,n))
        noise=rng.normal(scale=.2,size=(3,n)) + 2
        w=np.array([[2.,-1.],[.3,.8],[-.9,.6]])
        eeg=noise+w@eog
        model=fit_eog_regression(eeg,eog)
        self.assertTrue(np.allclose(model.coefficients,w,atol=.015))
        cleaned=model.apply(eeg,eog)
        self.assertTrue(np.allclose(cleaned.mean(axis=1),eeg.mean(axis=1)))
        self.assertLess(np.std(cleaned-noise),.05)
        for fold in blocked_holdout(eeg,eog):
            self.assertLess(fold["median_abs_eog_r_after"],.05)
            self.assertGreater(fold["median_abs_eog_r_before"],.3)

    def test_reject_constant_and_collinear_predictors(self):
        x=np.arange(10,dtype=float)[None,:]
        with self.assertRaises(ValueError): fit_eog_regression(x,np.ones_like(x))
        with self.assertRaises(ValueError): fit_eog_regression(x,np.vstack([x,x]))

    def test_nonfinite_or_unaligned_input(self):
        with self.assertRaises(ValueError): fit_eog_regression(np.zeros((2,10)),np.zeros((1,9)))
        with self.assertRaises(ValueError): fit_eog_regression(np.full((2,10),np.nan),np.zeros((1,10)))
