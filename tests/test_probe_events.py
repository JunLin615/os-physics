import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.probe_resets import events


class ProbeEvents(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(Path("studies/probe_events.json").read_text())

    def test_profile_full_offsets(self):
        rows = events(**self.data)["scenarios"]
        W = np.linalg.inv(self.data["covariance_K2"])
        for row, k, expected, theory in zip(rows, [3, 2, 3], [True, False, False],
                                           [[0,0,.4,0,.1], [0,0,.4,0,.1], [0,0,.2,.2,.05]]):
            # Profile two nuisance intercepts directly in the full likelihood.
            design = np.eye(2)[(np.arange(5) >= k).astype(int)]
            delta = np.subtract([.1,.1,.5,.3,.4], theory)
            fit = np.linalg.solve(design.T @ W @ design, design.T @ W @ delta)
            residual = delta-design @ fit
            branch = row["prediction"]["branches"][0]
            self.assertAlmostEqual(branch["joint_score"][0][0], residual @ W @ residual)
            self.assertEqual(branch["covered"], [[expected]])
            self.assertEqual(branch["retained"], [[True]])
        self.assertEqual(rows[3]["prediction"]["branches"][0]["bounded_indices"], [4])
        self.assertIsNone(rows[4]["prediction"])

    def test_between_samples(self):
        self.data["scenarios"] = [dict(delay_s=0, resets_s=[-1, 2.1, 2.9, 10])]
        self.assertEqual(events(**self.data)["scenarios"][0]["reset_schedule"], [3])
        self.data["scenarios"][0]["delay_s"] = np.nan
        with self.assertRaises(ValueError):
            events(**self.data)
