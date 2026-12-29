import unittest

import numpy as np

from benchmarks.cell_reference import case
from os_physics import solve
from os_physics.identify import solve as identify


class Reference(unittest.TestCase):
    def test_repeated(self):
        result = identify(**case(True))
        self.assertEqual(result["rank"], 2)
        self.assertIsNone(result["std"])
        self.assertGreater(result["holdout"][2]["unresolved_mixed_sensitivity"], 8.)

    def test_signed(self):
        req = case()
        result = identify(**req)
        self.assertEqual(result["units"], ["1", "1/N", "N"])
        self.assertEqual(result["rank"], 3)
        p = 1500.
        # Invert observations [zero,+p,-p] by even/odd decomposition.
        inverse = np.array([[0,.5/p,-.5/p],[-1/p**2,.5/p**2,.5/p**2],[1.,0,0]])
        loads = np.array([0.,p,-p,2200.,-2200.])
        scale = (1.01-4e-6*loads)*.0002*loads
        R = .25*np.eye(5)+np.outer(scale,scale)+.1**2
        measured = [r["value"] for r in result["training"]]
        np.testing.assert_allclose(result["estimates"], inverse@measured)
        np.testing.assert_allclose(result["covariance"], inverse@R[:3,:3]@inverse.T, rtol=1e-5, atol=1e-15)
        for i, load in enumerate(loads[3:]):
            row = result["holdout"][2*i]
            self.assertAlmostEqual(row["error"], 0.)
            contrast = np.r_[[load,load**2,1.]@inverse, -np.eye(2)[i]]
            self.assertAlmostEqual(row["prediction_std"]**2, contrast@R@contrast, places=6)
        self.assertAlmostEqual(result["holdout"][1]["prediction_z"], 3.368575, places=5)

    def test_limits(self):
        model = case()["experiments"][1]["model"]
        data = model["restraint"]
        for standard in ([4000.], [], [True]):
            data["standard_N"] = standard
            with self.assertRaises(ValueError):
                solve(model)
        del data["standard_N"]
        with self.assertRaisesRegex(ValueError, "standard"):
            solve(model)
