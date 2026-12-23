import unittest

import numpy as np

from eegstudy.awake_context import center_grid, frozen_log_z, manual_holds, nearest_window, centered_epoch_budget
from eegstudy.artifact_qc import positive_robust_z


class AwakeContextTests(unittest.TestCase):
    def test_grid_preserves_center_and_never_crosses_recording_edges(self):
        starts, ids = center_grid(75001,1250,30000,True)
        self.assertEqual(len(ids),60)
        self.assertEqual(starts[ids==0].item(),30000)
        self.assertEqual(starts[ids==11].item(),43750)
        self.assertGreaterEqual(starts[0],0)
        self.assertLessEqual(starts[-1]+1250,75001)
        s,i=center_grid(15000,1250,0,False)
        np.testing.assert_array_equal(i,np.arange(12))

    def test_frozen_baseline_matches_original_center_and_holds_new_excursion(self):
        x=np.arange(1,17,dtype=float)[:,None]
        center=np.zeros(16,bool);center[2:14]=True
        z=frozen_log_z(x,center)
        np.testing.assert_allclose(z[center],positive_robust_z(x[center]))
        changed=x.copy();changed[14:]*=1e6
        np.testing.assert_array_equal(z[center],frozen_log_z(changed,center)[center])

    def test_zero_mad_novel_positive_excursion(self):
        x=np.ones((14,2));x[-1,1]=2
        center=np.arange(14)<12
        z=frozen_log_z(x,center)
        self.assertTrue(np.isinf(z[-1,1]))
        self.assertEqual(z[-1,0],0)
        self.assertFalse(np.any(z[center]))

    def test_annotation_projection_and_padding(self):
        ids=np.arange(-2,15)
        ann={("1046","SED",0):dict(decision="reject_probable"),
             ("1046","SED",5):dict(decision="hold_review",reason="Iz localized excursion"),
             ("1046","SED",7):dict(decision="hold_review",reason="uncertain")}
        hold=manual_holds(ids,"1046","SED",ann,["Iz"])
        np.testing.assert_array_equal(ids[hold],[-1,0,1,7])

    def test_disjoint_epoch_budget_is_not_a_contiguous_run(self):
        ids=np.arange(12);mask=(ids%2==0)
        self.assertIsNone(nearest_window(mask,ids,4))
        self.assertEqual(centered_epoch_budget(mask,ids,4),[2,4,6,8])
        self.assertIsNone(centered_epoch_budget(mask,ids,7))

    def test_window_center_priority_tie_and_no_stitch(self):
        ids=np.arange(-4,16);mask=np.zeros(len(ids),bool)
        mask[(ids>=0)&(ids<4)]=True
        mask[(ids>=8)&(ids<12)]=True
        j=nearest_window(mask,ids,4)
        self.assertEqual(ids[j],0)
        self.assertIsNone(nearest_window(mask,ids,5))
        mask[(ids>=4)&(ids<8)]=True
        self.assertEqual(ids[nearest_window(mask,ids,4)],4)


if __name__=="__main__":unittest.main()
