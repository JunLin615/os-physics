import unittest

import numpy as np

from benchmarks.tank_blind import experiment
from os_physics.tank_checks import solve


class Blind(unittest.TestCase):
    def test_holdout(self):
        data, _ = experiment(True, True)
        for prefix in ("", "wall_"):
            fit = data["study"]["efficiency_fit"]
            self.assertTrue(all(row[0] < 2 for row in fit[prefix+"readings"]))
        self.assertEqual(len(data["checks"]),8)
        row, = solve(**data)["scenarios"]
        self.assertEqual(row["fit"]["status"], "fitted")
        # At interval 0 the fitted slope is +.07 instead of -.07.
        expected = 1.04*8*.14*(-7.5/8)
        self.assertAlmostEqual(row["prediction"]["error_W"][0], expected)
        self.assertGreater(row["prediction"]["joint_score"], 800)
        np.testing.assert_allclose(row["prediction"]["error_W"][3::4], 0., atol=1e-9)

    def test_missing_zero(self):
        request, _ = experiment(True, False)
        row, = solve(**request)["scenarios"]
        self.assertEqual(row["fit"]["rank"], 11)
        self.assertNotIn("prediction", row)
