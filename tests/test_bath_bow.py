import unittest

import numpy as np

from benchmarks.bath_bow import measure, model
from os_physics import solve


class BowTests(unittest.TestCase):
    def test_free_thermal_curvature(self):
        for mirror in (False, True):
            solid = model(2, 2, 2, None, mirror)
            # 6 K bath difference. The slab drops 4/7 of it.
            self.assertAlmostEqual(measure(solid)["delta_y_rad"], -2e-5*6*4/7/2, places=13)
            self.assertLess(np.max(abs(np.array(solve(solid)["stress_Pa"]))), 1e-4)

    def test_shear_sign_and_symmetry(self):
        linear = measure(model(2, 2, 1, 2e15))
        quadratic = measure(model(2, 2, 2, 2e15))
        self.assertGreater(linear["delta_y_rad"], 2e-5)
        self.assertLess(quadratic["delta_y_rad"], -2e-5)
        for row in (linear, quadratic):
            self.assertLess(abs(row["common_y_rad"]), 1e-13)
            self.assertLess(row["residual_N"], 1e-11)
