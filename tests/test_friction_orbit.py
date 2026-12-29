import unittest
import numpy as np
from benchmarks.friction_orbit import compare, straight


class FrictionOrbit(unittest.TestCase):
    def test_turning(self):
        coarse, fine = map(compare, (8, 16))
        for result in (coarse, fine):
            self.assertAlmostEqual(result["deposited_J"], .5*result["work_J"], places=15)
            self.assertAlmostEqual(result["elastic_J"], 4.5e-6, places=15)
        self.assertLess(fine["final_anchor_error_m"], .6*coarse["final_anchor_error_m"])
        self.assertLess(abs(fine["error_J"]), .6*abs(coarse["error_J"]))

    def test_straight(self):
        start = np.array([3., 0.])
        spring, travel = straight(start, np.array([-9., 0.]), 3.)
        np.testing.assert_allclose(spring, [-3., 0.])
        self.assertAlmostEqual(travel, 3.)
        motion = np.array([-4., 6.])
        spring, travel = straight(start, motion, 3.)
        # Compare the analytic chord against many small disk projections.
        state, distance = start, 0.
        for _ in range(4096):
            trial = state + motion/4096
            norm = np.linalg.norm(trial)
            distance += max(0., norm-3.)
            state = trial/max(1., norm/3.)
        np.testing.assert_allclose(state, spring, atol=.001)
        self.assertLess(abs(distance-travel), .001)
