import unittest

import numpy as np

from benchmarks.tank_law import evaluate, experiment
from os_physics.tank_law import bath_weights


class BathLaw(unittest.TestCase):
    def test_nonuniform_clock_and_unsorted_baths(self):
        weights = np.asarray(bath_weights([7, 9, 12, 17], [320, 300], 305))
        self.assertTrue((weights >= 0).all())
        np.testing.assert_allclose(weights.sum(axis=2), 1.)
        # Cold law u², hot law 1-u²; held bath is 1/4 of the way up.
        u2 = np.square([.1, .35, .75])
        np.testing.assert_allclose(weights @ [0, 0, 1, 1, 1, 0], [1-u2, u2, .25+.5*u2])

    def test_unsupported(self):
        for args in [([0, 1], [300, 320], 296), ([0, 1], [300, 300], 300),
                     ([0, 1, 1], [300, 320], 310), ([0, 1], [300, np.nan], 310)]:
            with self.assertRaises(ValueError):
                bath_weights(*args)

    def test_independent_ode(self):
        row = evaluate(False, False)
        self.assertEqual(row["rank"], row["parameters"])
        self.assertLess(abs(row["error_J"]), 1e-8)
        self.assertLess(row["probe_rmse_K"], 1e-8)
        self.assertLess(row["wall_rmse_K"], 1e-8)

    def test_aliased_change(self):
        base, _ = experiment()
        changed, _ = experiment(True)
        for key in ["training", "efficiency_fit"]:
            self.assertEqual(base["study"][key], changed["study"][key])
        self.assertEqual(base["checks"], changed["checks"])
        for prefix in ["", "wall_"]:
            rows = changed["study"]["efficiency_fit"][prefix+"readings"]
            self.assertTrue(all(r[0] < 2 for r in rows))
        sparse = evaluate(True, False)
        dense = evaluate(True, True)
        self.assertLess(sparse["joint_score"], 1e-12)
        self.assertGreater(sparse["error_J"], 10*sparse["local_std_J"])
        self.assertAlmostEqual(sparse["error_J"], dense["error_J"])
        self.assertAlmostEqual(dense["error_W"][1], 8*.10*1.04)
        self.assertGreater(dense["joint_score"], 2000)
