from copy import deepcopy
import unittest

import numpy as np

from benchmarks.tank_checks import experiment
from os_physics.tank_checks import solve


class PowerChecks(unittest.TestCase):
    def test_independent_calibration_and_common_scale(self):
        data, truth = experiment()
        data["standards_W"].pop(2)
        saved = deepcopy(data)
        nominal, scaled, missing = solve(**data)["scenarios"]
        self.assertEqual(data, saved)
        self.assertEqual(missing["fit"]["rank"], 18)
        self.assertNotIn("prediction", missing)
        pred = nominal["prediction"]
        np.testing.assert_allclose(pred["error_W"], 0., atol=1e-9)
        heat = nominal["fit"]["holdout"]["heat"]["total_exported_J"]
        self.assertAlmostEqual(heat, truth[-1, 3], 8)
        self.assertAlmostEqual(scaled["fit"]["holdout"]["heat"]["total_exported_J"],
                               1.02*heat, 8)
        np.testing.assert_allclose(scaled["prediction"]["error_W"],
                                   [4*1.04*(1/1.02-1), .5*.94*(1/1.02-1), 0., 0.], atol=1e-9)

        # Direct calibration from wall zeros at 25 and 55.5 s and 1 W at 30 s.
        # Interpolate to 35 s, then add half the baseline-corrected 1 W response.
        w = (35-25-.5*(30-25))/(55.5-25)
        coeff = np.array([.5-w, w, .5])
        expected = .02**2*(.7*(coeff@coeff)+.3)+.01**2
        self.assertAlmostEqual(pred["covariance_W2"][1][1], expected, 12)

    def test_invalid(self):
        data, _ = experiment()
        for refs in ([[0, 1]], [[0, -1, 0, 1]], [[0, 1, np.nan, 1]]):
            with self.assertRaisesRegex(ValueError, "standards_W"):
                solve(**dict(data, standards_W=refs))
        for interval, power in ((0, 3.), (None, None), (-1, None), (None, -1.)):
            with self.assertRaises(ValueError):
                solve(**dict(data, checks=[["wall", interval, power, 5., 2., .1]]))

    def test_shared_readout_noise(self):
        data, _ = experiment()
        data["standards_W"] = data["standards_W"][:1]
        n = len(data["study"]["efficiency_fit"]["power_correlation"])
        root = .7*np.eye(n+4)+.3
        result = solve(**data, joint_correlation=root)
        pred = result["scenarios"][0]["prediction"]
        w = (35-25-.5*(30-25))/(55.5-25)
        coeff = np.array([.5-w, w, .5])
        # All three wall training sigmas are .02 W. Their coefficients
        # sum to one. A common readout term cancels only up to .02-.01.
        expected = .7*(.02**2*(coeff@coeff)+.01**2)+.3*(.02-.01)**2
        self.assertAlmostEqual(pred["covariance_W2"][1][1], expected, 12)
        with self.assertRaisesRegex(ValueError, "training block"):
            solve(**data, joint_correlation=np.eye(n+4))
