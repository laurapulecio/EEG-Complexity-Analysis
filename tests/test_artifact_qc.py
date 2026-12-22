import unittest
import numpy as np
from eegstudy.artifact_qc import max_constant_run,raw_technical_screen,positive_robust_z,pad_rejections,common_interval

class ArtifactQCTests(unittest.TestCase):
    def test_raw_plateau_and_flat(self):
        a=np.array([[0,1,2,2,2,3,4,5,6,7],[0,1,2,3,4,5,6,7,8,9],[0]*10])*1e-6
        np.testing.assert_array_equal(max_constant_run(a),[3,1,10])
        np.testing.assert_array_equal(raw_technical_screen(a,10)["technical_flag"],[True,False,True])
    def test_padding_no_wrap(self):
        self.assertEqual(pad_rejections([True,False,False,False]).tolist(),[True,True,False,False])
    def test_matched_contiguous(self):
        self.assertEqual(common_interval([[1]*12,[1]*12,[1]*12],6),(3,9))
        self.assertEqual(common_interval([[1,1,1,0,1,1],[1,1,0,1,1,1]],2),(0,2))
        self.assertIsNone(common_interval([[1,0,1,0],[0,1,0,1]],2))
    def test_robust_zero_mad(self):
        np.testing.assert_array_equal(positive_robust_z(np.ones((12,2))),np.zeros((12,2)))

if __name__=="__main__":unittest.main()
