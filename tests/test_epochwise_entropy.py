import unittest
import numpy as np

from eegstudy.epochwise_entropy import epoch_shannon, shared_edges, standardize_epochs
from eegstudy.metrics import shannon_entropy


class EpochwiseEntropyTests(unittest.TestCase):
    def test_known_distinct_epoch_histograms(self):
        a=np.array([[0.,0.,0.,0.],[1.,1.,1.,1.]])
        h=epoch_shannon(a,[-.5,.5,1.5])
        self.assertEqual(h.pooled_bits,1.)
        self.assertEqual(h.mean_epoch_bits,0.)
        self.assertEqual(h.heterogeneity_bits,1.)
        self.assertEqual(h.sample_count,8)
        self.assertEqual(h.occupied_bins,2)

    def test_hist_sum_equivalent_to_marginal_distribution(self):
        x=np.array([[0,1,2,3],[3,1,0,0]])
        e=shared_edges([x],bins=4)
        h=epoch_shannon(x,e)
        self.assertAlmostEqual(h.pooled_bits,shannon_entropy(x.ravel(),e))
        self.assertAlmostEqual(h.pooled_bits,epoch_shannon(x[::-1,::-1],e).pooled_bits)

    def test_common_edges_and_no_clipping(self):
        a=np.array([[0.,10.]]);b=np.array([[-3.,2.]])
        e=shared_edges([a,b],10)
        self.assertEqual(e[0],-3.)
        self.assertEqual(e[-1],10.)
        self.assertEqual(epoch_shannon(a,e).sample_count,2)
        with self.assertRaises(ValueError):epoch_shannon(a,[-1.,0.,1.])
        with self.assertRaises(ValueError):epoch_shannon(a,[0.,1.,1.])

    def test_affine_standardization_removes_scale_offset(self):
        x=np.array([[1.,2.,3.],[4.,6.,7.]])
        a,_,_=standardize_epochs(x);b,_,_=standardize_epochs(8*x-14)
        np.testing.assert_allclose(a,b)
        e=shared_edges([a,b],4)
        self.assertAlmostEqual(epoch_shannon(a,e).pooled_bits,epoch_shannon(b,e).pooled_bits)
        with self.assertRaises(ValueError):standardize_epochs(np.ones((2,3)))

    def test_same_hist_different_temporal_order(self):
        x=np.array([[0,0,0,1,1,1],[0,1,0,1,0,1]])
        h=epoch_shannon(x,[-.5,.5,1.5])
        self.assertEqual(h.epoch_bits,(1.,1.))
        self.assertEqual(h.heterogeneity_bits,0.)

if __name__=="__main__":unittest.main()
