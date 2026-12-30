import unittest

import numpy as np

from benchmarks.shoe_face_space import dense_coupon, means, study


class DetachedSpace(unittest.TestCase):
    def test_uniform_free_rod(self):
        travel, P, _, _, ds = dense_coupon(nodal=True, divisions=2, detached=True)
        np.testing.assert_allclose(travel@P@np.ones(27), 4e-7, atol=1e-19)
        np.testing.assert_allclose(ds@np.ones(27), 0., atol=1e-7)

    def test_exact_averages(self):
        for n in (1, 2):
            result = study(n)
            exact = result["cases"]["integrated"]
            self.assertAlmostEqual(exact["mean_K"], result["continuum_K"][0], places=11)
            self.assertAlmostEqual(exact["max_m"], study(n, 16, 18)["cases"]["integrated"]["max_m"],
                                   delta=1e-17)
            self.assertEqual(exact["free_overlap_m"] > 0, n == 1)
            self.assertGreater(result["cases"]["interpolated"]["free_overlap_m"], 0.)

    def test_thermal_discretization(self):
        rows = study(3)["cases"]
        self.assertLess(rows["interpolated"]["free_overlap_m"], 0.)
        for key in ("lumped", "reversible"):
            self.assertGreater(rows[key]["free_overlap_m"], 0.)
            self.assertLess(rows[key]["uniform_travel_m"], 2e-6)

    def test_reject_nonlayer(self):
        with self.assertRaises(ValueError):
            means(np.arange(4.), np.array([[0, 1, 2, 3]]), 4, 8)
