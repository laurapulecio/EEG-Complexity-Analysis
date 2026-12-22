import unittest
import numpy as np
from eegstudy.reference import auxiliary_types
from eegstudy.validation import channel_screen, fixed_window_qc, contiguous_window_summary

class ValidationTests(unittest.TestCase):
    def test_optional_emg_but_required_eog(self):
        self.assertEqual(auxiliary_types(["C3","VEOG","HEOG"]),{"VEOG":"eog","HEOG":"eog"})
        self.assertEqual(auxiliary_types(["VEOG","HEOG","EMG"])["EMG"],"emg")
        with self.assertRaises(ValueError): auxiliary_types(["VEOG","EMG"])
    def test_near_flat_and_large_signal(self):
        t=np.linspace(0,10,1000)
        x=np.stack([20*np.sin(t),25*np.cos(t),.3*np.sin(t),200*np.sin(t),np.zeros_like(t)])*1e-6
        q=channel_screen(x)
        self.assertEqual(q["technical_flag"].tolist(),[False,False,True,False,True])
        self.assertGreater(q["sd_uv"][3],100)
    def test_relative_rule_does_not_exclude_all_low_signals(self):
        t=np.linspace(0,10,1000)
        x=np.stack([.8*np.sin(t),.8*np.cos(t),.9*np.sin(t)])*1e-6
        self.assertFalse(channel_screen(x)["technical_flag"].any())
    def test_contiguous_qc_not_stitched(self):
        x=np.zeros((3,200));x[0,55]=200e-6;x[2,105]=300e-6
        target,scalp=fixed_window_qc(x,10,[0,1],[True,True,True],150)
        self.assertEqual(target.tolist(),[True,False,True,True])
        self.assertEqual(scalp.tolist(),[True,False,False,True])
        self.assertEqual(contiguous_window_summary(target)["longest_contiguous_s"],10)

if __name__=="__main__": unittest.main()
