import unittest

import numpy as np

from benchmarks.layer_crossing import run


class Crossing(unittest.TestCase):
    def test_unheated(self):
        result = run(3, False)
        for point in result["points"].values():
            np.testing.assert_allclose(point["stress_Pa"], [350e6*point["point_m"][0]]+[0]*5,
                                       rtol=0, atol=1e-6)
        for bands in result["bands_m3"].values():
            for side in zip(*bands):
                np.testing.assert_allclose(side, result["analytic_m3"], atol=1e-19, rtol=0)

    def test_hot(self):
        coarse, aligned = run(3, True), run(6, True)
        for result in coarse, aligned:
            self.assertEqual(len(result["points"]), 48)
            self.assertLess(result["max_difference_Pa"], 1e-6)
            for point in result["points"].values():
                if point["point_m"][0] == .01:
                    self.assertAlmostEqual(point["rise_K"], 11.)
        for name, point in coarse["points"].items():
            np.testing.assert_allclose(point["stress_Pa"], aligned["points"][name]["stress_Pa"],
                                       rtol=0, atol=1e-6)
        for key, rows in coarse["bands_m3"].items():
            for a, b in zip(rows, aligned["bands_m3"][key], strict=True):
                self.assertLessEqual(max(a[0], b[0]), min(a[1], b[1]))
            for result in (coarse, aligned):
                bounds = result["bands_m3"][key]
                inner = result["supported_m3"][key]
                self.assertGreater(sum(inner), sum(a for a, _ in bounds))
                for (low, high), value in zip(bounds, inner, strict=True):
                    self.assertTrue(low <= value <= high)
