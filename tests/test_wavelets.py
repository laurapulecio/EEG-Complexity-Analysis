import importlib.util
import unittest
import numpy as np
from eegstudy.spectral import dwt_details, morlet_cwt

@unittest.skipUnless(importlib.util.find_spec("pywt"), "PyWavelets not installed")
class WaveletTests(unittest.TestCase):
    def test_dwt_frequency_label_and_length(self):
        x=np.sin(2*np.pi*10*np.arange(2500)/250)
        details=dwt_details(x,250,level=6)
        self.assertEqual(details[4][:2],(7.8125,15.625))
        self.assertEqual(len(details[4][2]),len(x))

    def test_morlet_localizes_frequency(self):
        x=np.sin(2*np.pi*10*np.arange(2500)/250)
        coeff,f=morlet_cwt(x,250,np.arange(5.,16.))
        self.assertAlmostEqual(f[np.argmax(np.mean(abs(coeff[:,250:-250])**2,axis=1))],10,delta=1)
