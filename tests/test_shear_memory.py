import math
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.shear_memory import compare
from os_physics.shear_memory import pair_step


class Memory(unittest.TestCase):
    def test_open_relaxation_and_frictionless_travel(self):
        for dt in (1e-8, .2, 20., 1e18):
            r = pair_step([1., -1.], [2., 3.], 1., dt, 2., None)
            np.testing.assert_allclose(r["viscous_J_m2"], -math.expm1(-2*dt)*np.array([1., 1.5]))
            self.assertEqual(r["slip_m"], 0.)
            self.assertLess(abs(r["residual_J_m2"]), 1e-14)
        self.assertEqual(pair_step([0., 0.], [1., 1.], 1., 1., 2., 0.)["slip_m"], 2.)

    def test_reversal_vs_direct_rate_integration(self):
        k = np.array([1., 2.])
        v = -2/3

        def rate(t, y):
            force = np.clip((sum(y[:2])+v)/1.5, -1., 1.)
            de = force/k-y[:2]
            return [*de, *(k*de**2), abs(v-de.sum()), force*v]

        ref = solve_ivp(rate, (0., 6.), [2., 1., 0., 0., 0., 0.], atol=1e-12,
                        rtol=1e-11, max_step=.02)
        self.assertTrue(ref.success)
        r = pair_step([2., 1.], k, 1., 6., -4., 1.)
        self.assertEqual([p["mode"] for p in r["pieces"]], ["slide", "stick", "slide"])
        actual = [*r["extension_m"], *r["viscous_J_m2"], r["slip_m"], r["work_J_m2"]]
        np.testing.assert_allclose(actual, ref.y[:, -1], atol=1e-8, rtol=0.)
        self.assertLess(abs(r["residual_J_m2"]), 2e-15)

    def test_swapping_only_b_changes_loss(self):
        same, swap = compare(False), compare(True)
        self.assertGreater(swap["mean_friction_J_m2"], 4*same["mean_friction_J_m2"])
        self.assertLess(abs(compare(True, .1)["mean_friction_J_m2"]
                            -compare(False, .1)["mean_friction_J_m2"]), 1e-14)

    def test_stationary_creep_and_validation(self):
        r = pair_step([2., 1.], [1., 2.], 1., .1, 0., 1.)
        self.assertAlmostEqual(r["friction_J_m2"], -1.5*math.expm1(-.1))
        self.assertEqual(r["work_J_m2"], 0.)
        with self.assertRaises(ValueError):
            pair_step([2., 1.], [1., 2.], 1., .1, 0., -1.)
