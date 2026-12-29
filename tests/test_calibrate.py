import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics.calibrate import solve


class Calibration(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/calibration.json").read_text())

    def test_pulse_holdout(self):
        r = solve(**self.case)
        self.assertAlmostEqual(r["conductance_W_K"][0], 2)
        # First two derivatives w.r.t. G are -0.5 and -1 K/(W/K).
        self.assertAlmostEqual(r["std_W_K"][0], .05/np.sqrt(1.25))
        self.assertAlmostEqual(r["holdout_rmse_K"], 0)
        self.case["observations"][-1]["temperature_K"] += 10
        changed = solve(**self.case)
        self.assertAlmostEqual(changed["holdout_rmse_K"], 10)
        self.assertEqual(changed["conductance_W_K"], r["conductance_W_K"])
        self.assertEqual(changed["source"], self.case["source"])

    def test_steady_weighting(self):
        # Inverse variance ratio 4:1 gives 304 K and G = 8 W / 4 K.
        r = solve(model=dict(power_W=[8, 0], fixed_K={1: 300}, links=[[0, 1, 1]]),
                  link_indices=[0], source="synthetic steady replicates",
                  observations=[dict(node=0, temperature_K=303, sigma_K=1),
                                dict(node=0, temperature_K=308, sigma_K=2)])
        self.assertAlmostEqual(r["conductance_W_K"][0], 2)
        self.assertAlmostEqual(r["chi_square"], 5)
        self.assertAlmostEqual(r["std_W_K"][0], 1/np.sqrt(5))

    def test_nonidentifiable(self):
        # Two parallel paths affect readings through their sum alone.
        self.case["model"]["links"] = [[0, 1, 1], [0, 1, 1]]
        r = solve(**dict(self.case, link_indices=[0, 1]))
        self.assertEqual(r["rank"], 1)
        self.assertFalse(r["locally_identifiable"])
        self.assertIsNone(r["std_W_K"])
        self.assertIsNone(r["covariance_W2_K2"])

    def test_validation(self):
        for row in (dict(sigma_K=0), dict(time_s=.25), dict(node=-1), dict(holdout="no")):
            with self.subTest(row=row), self.assertRaises(ValueError):
                solve(**dict(self.case, observations=[dict(self.case["observations"][0], **row)]))
        with self.assertRaises(ValueError):
            solve(**dict(self.case, source=""))
