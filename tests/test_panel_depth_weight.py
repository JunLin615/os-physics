import unittest

import numpy as np

from benchmarks.panel_depth_weight import compare


class DepthWeight(unittest.TestCase):
    def test_subcell_response(self):
        full, mixed, half = [compare(32, 20, 32, 128, w) for w in (.5, .75, 1.)]
        np.testing.assert_allclose(full["grid_K"], half["grid_K"])
        for key in ("smooth_K", "staircase_K", "grid_K"):
            np.testing.assert_allclose(mixed[key], np.mean([full[key], half[key]], axis=0))
        self.assertGreater(mixed["smooth_K"][1], full["smooth_K"][1])
        for d, w in ((3, .75), (16, 1.1)):
            with self.assertRaises(ValueError):
                compare(32, 20, d, 128, w)

    def test_modal_refinement(self):
        coarse = compare(32, 20, 16, 128)
        fine = compare(64, 20, 16, 256)
        error = 1e6*abs(np.subtract(coarse["staircase_K"], fine["staircase_K"]))
        self.assertTrue(np.all(error < np.add(coarse["staircase_radius_uK"], fine["staircase_radius_uK"])))
        self.assertLess(fine["staircase_radius_uK"][1], coarse["staircase_radius_uK"][1]/7)
