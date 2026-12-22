import unittest
import numpy as np
from eegstudy.ica_qc import balanced_epoch_indices,ocular_component_scores,select_ocular_components

class ICAQCTests(unittest.TestCase):
    def test_balancing_uses_only_eligible(self):
        a,b=balanced_epoch_indices([[1,1,1,1,1,0],[0,1,0,1,1,1]],[0,1,2,3,4])
        self.assertEqual(a.tolist(),[0,2,4])
        self.assertEqual(b.tolist(),[1,3,4])
    def test_component_rule_and_overflow(self):
        r=np.array([[.4,.1],[.8,.1],[.2,.1],[.1,.5]])
        z=np.array([2.,1.,3.,3.])
        self.assertEqual(select_ocular_components(r,z),([0,3],True))
        self.assertEqual(select_ocular_components(r,z,max_components=1),([0,3],False))
    def test_scores_synthetic(self):
        t=np.linspace(0,10,1000);s=np.array([np.sin(t),np.cos(10*t)])
        maps=np.array([[2.,.5],[2.,.5],[.5,2.],[.5,2.]])
        r,z=ocular_component_scores(s,np.array([s[0],np.sin(17*t)]),maps,[0,1],[2,3])
        self.assertAlmostEqual(r[0,0],1);self.assertEqual(z.tolist(),[4.,.25])

if __name__=="__main__":unittest.main()
