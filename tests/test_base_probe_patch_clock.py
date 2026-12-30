import unittest

import numpy as np

from benchmarks.base_probe_patch_clock import compare, envelope
from benchmarks.base_probe_sparse_patch import study


class PatchClock(unittest.TestCase):
    def test_grid_vs_direct(self):
        clock = study(1, per_ms=10)
        indices = [0, 20, 175, 635, -1]
        offsets = np.array(clock["offsets_s"])[indices]
        direct = study(1, offsets=offsets)
        for key in ("corrected_m", "window_bound_m"):
            np.testing.assert_allclose(np.array(clock[key])[indices], direct[key],
                                       rtol=0., atol=1e-14)
        finer = study(1, per_ms=20)
        np.testing.assert_allclose(clock["interpolation_m"], np.array(finer["interpolation_m"])*4)
        error = np.array(finer["corrected_m"])[1::2]-(
            np.array(clock["corrected_m"])[1:]+np.array(clock["corrected_m"])[:-1])/2
        self.assertTrue(np.all(abs(error) < clock["interpolation_m"]))

    def test_right_tail(self):
        row = envelope([0., 1., 2.], np.array([0., 2., -1.]), np.array([0., .1, .5]), .25)
        np.testing.assert_allclose(row["min_range_m"], [-1.75, -.5])
        np.testing.assert_allclose(row["max_range_m"], [1.9, 2.75])

    def test_shared_clock(self):
        pair = compare(1, 2, 9, 10)
        change = pair["fine_minus_base"]["second"]
        self.assertAlmostEqual(change["nominal_m"],
                               pair["fine"]["second"]["nominal_m"]-pair["base"]["second"]["nominal_m"])
        self.assertLess(change["min_range_m"][1], 0.)
        self.assertGreater(change["max_range_m"][0], 0.)
        with self.assertRaises(ValueError):
            compare(2, 1)
        with self.assertRaises(ValueError):
            study(1, per_ms=0)
