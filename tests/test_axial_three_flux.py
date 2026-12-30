import unittest

import numpy as np
from benchmarks.axial_three_flux import unit, study


class ThreeFlux(unittest.TestCase):
    def test_kernel_matching(self):
        times = np.array([.8, .81])
        np.testing.assert_allclose(unit(times), unit(times, .9), rtol=0, atol=1e-12)
        np.testing.assert_array_equal(unit(np.zeros(1)), np.zeros((2, 1)))

    def test_right_detached(self):
        a, b = study(16), study(64)
        for row in (a, b):
            self.assertLess(row["max_right_flux_correction_W_m2"], 1e-7)
            last = row["snapshots"][-1]
            self.assertAlmostEqual(last["right_free_nm"], 79.4052, delta=.0001)
            self.assertLess(last["right_overlap_nm"], 0.)
            self.assertLess(last["compression_N"][0], 1e-10)
        self.assertAlmostEqual(b["snapshots"][-1]["right_overlap_nm"], -.5, delta=.02)

    def test_incipient_right_touch(self):
        a, b = [study(hz, onset=True) for hz in (32, 128)]
        self.assertEqual(a["snapshots"], study(32)["snapshots"])
        self.assertLess(b["right_touch_s"], a["right_touch_s"])
        self.assertAlmostEqual(b["right_touch_s"], 7.001641, delta=.00001)
        self.assertEqual(b["max_right_flux_correction_W_m2"], 0.)
