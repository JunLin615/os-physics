import unittest

import numpy as np

from benchmarks.layer_work_bounds import airy, study


class WorkBounds(unittest.TestCase):
    def test_air_tractions(self):
        # Zero on the loaded face, continuous normal column at each knot.
        axis = np.linspace(0., .01, 7)

        def evaluate(x, cell):
            ids, data = airy(x, cell, axis)
            full = np.zeros((7, 7, 6, 120))
            full[..., ids] = data
            return full

        for k in range(6):
            row = evaluate((k+.25)*.02/6, k)
            np.testing.assert_allclose(row[[0, -1]][:, :, [1, 3, 4]], 0., atol=1e-12)
            np.testing.assert_allclose(row[:, [0, -1]][:, :, [2, 4, 5]], 0., atol=1e-12)
            x = (k+1)*.02/6
            right = evaluate(x, k+1) if k < 5 else np.zeros_like(row)
            np.testing.assert_allclose((evaluate(x, k)-right)[:, :, [0, 3, 5]], 0., atol=1e-12)

    def test_zero(self):
        row = study(6, 2, False)
        self.assertLess(abs(row["direct_N"]), 1e-9)
        for key in ("axial", "longitudinal", "all_planes"):
            self.assertLess(row[key]["radius_N"], 1e-9)

    def test_independent_work_and_quadrature(self):
        row = study(6, 2, True)
        fine = study(6, 2, True, extra=1)
        self.assertAlmostEqual(row["weak_N"], row["direct_N"], delta=1e-8)
        self.assertGreater(row["axial"]["limits_N"][1], 0)
        self.assertLess(row["all_planes"]["limits_N"][1], 0)
        for key in ("axial", "longitudinal", "all_planes"):
            np.testing.assert_allclose(row[key]["limits_N"], fine[key]["limits_N"],
                                       rtol=0., atol=1e-7)
            self.assertLessEqual(row["all_planes"]["radius_N"], row[key]["radius_N"])
