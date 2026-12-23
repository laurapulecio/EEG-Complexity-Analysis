"""Synthetic checks for the exploratory electrode-locality rules."""
import unittest
import numpy as np
from eegstudy.electrode_evidence import (
    nearest_active, local_amplitude, isolated_jump, recurrent_evidence,
)


class ElectrodeEvidenceTests(unittest.TestCase):
    def test_nearest_never_uses_excluded_channel(self):
        coords = np.c_[np.arange(7), np.zeros((7, 2))]
        near = nearest_active(coords, [True, False, True, True, True, True, True])
        self.assertEqual(near[0], [2, 3, 4, 5])
        self.assertNotIn(1, near)

    def test_large_independent_amplitude_vs_shared(self):
        rng = np.random.default_rng(25)
        x = rng.normal(size=(5, 1250)) * 3e-6
        x[0] *= 30
        self.assertTrue(local_amplitude(x, 0, [1, 2, 3, 4])["flag"])
        x[1:] += x[0] / 4
        self.assertFalse(local_amplitude(x, 0, [1, 2, 3, 4])["flag"])

    def test_large_step_and_coincident_auxiliary(self):
        d = np.full((7, 100), 2.)
        d[0, 30] = 150.
        r = isolated_jump(d, 0, [1, 2, 3, 4], range(7), 1000)
        self.assertTrue(r["isolated_advisory"])
        self.assertEqual(r["sample_index"], 31)
        d[6, 32] = 101.
        r = isolated_jump(d, 0, [1, 2, 3, 4], range(7), 1000)
        self.assertFalse(r["isolated_advisory"])
        self.assertEqual(r["other_coincident_channels"], 1)

    def test_step_relative_size_and_absolute_threshold(self):
        d = np.full((6, 100), 30.)
        d[0, 0] = 110.
        self.assertFalse(isolated_jump(d, 0, [1, 2, 3, 4], range(6), 1000)["isolated_advisory"])
        d[:] = 2.
        d[0, 0] = 100.
        self.assertFalse(isolated_jump(d, 0, [1, 2, 3, 4], range(6), 1000)["jump_advisory"])

    def test_recurrence_requires_same_epoch(self):
        rows = [dict(pre_local=True, post_local=True, native_local=False, isolated_jump=True),
                dict(pre_local=False, post_local=True, native_local=True, isolated_jump=True),
                dict(pre_local=True, post_local=True, native_local=True, isolated_jump=True)]
        result = recurrent_evidence(rows)
        self.assertEqual(result["local_overlap_epochs"], 1)
        self.assertEqual(result["isolated_jump_epochs"], 3)


if __name__ == "__main__":
    unittest.main()
