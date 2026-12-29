import unittest
import numpy as np
from benchmarks.friction_orbit import compare, straight, orbit
from os_physics import solve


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

    def test_chord(self):
        result = compare(8, "chord")
        self.assertLess(abs(result["update_error_J"]), 1e-16)
        self.assertLess(result["update_drift_m"], 1e-16)
        self.assertAlmostEqual(result["deposited_J"], .5*result["work_J"], places=15)
        model = orbit(8, "chord")
        last = solve(model)["history"][-1]
        reaction = np.sum(last["structure"]["reaction_N"], axis=0)
        np.testing.assert_allclose(reaction, -np.array(last["resultants"][0]["force_N"]))
        spring = np.array(model["steps"][-1]["support_m"][0]) + np.array(last["anchor_m"][0])
        np.testing.assert_allclose(spring*1e10, last["shear_Pa"][0])

    def test_chord_limits(self):
        model = orbit(4, "chord")
        model["steps"][1]["support_m"][0][0] = 1e-7
        with self.assertRaisesRegex(ValueError, "constant pressure"):
            solve(model)
        model["structure"]["fixed"].remove(3)
        with self.assertRaisesRegex(ValueError, "fixed contact"):
            solve(model)
