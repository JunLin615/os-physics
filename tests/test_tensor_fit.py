import unittest

import numpy as np

from benchmarks.tensor_fit import study
from os_physics import solve
from os_physics.identify import solve as fit


class TensorFit(unittest.TestCase):
    def test_rank_and_signed_powers(self):
        axial = fit(**study(False))
        self.assertEqual(axial["rank"],2)
        self.assertIsNone(axial["std"])
        self.assertAlmostEqual(sum(axial["estimates"][:2]),12.,places=5)
        self.assertGreater(axial["holdout"][0]["unresolved_log_sensitivity"],.01)
        both = fit(**study())
        self.assertEqual(both["rank"],3)
        self.assertEqual(both["holdout"][0]["unit"],"W")
        np.testing.assert_allclose(both["estimates"], [10,2,4])
        np.testing.assert_allclose(both["std"], [.02*np.sqrt(2)]*2+[.02])
        self.assertAlmostEqual(both["holdout"][0]["predicted"],-1.)

    def test_reject_bad_axes_and_scalar_overwrite(self):
        case = study()
        run = case["experiments"][0]
        run["bindings"] = {"conductivity_W_mK/0":"along"}
        with self.assertRaisesRegex(ValueError,"replace a tensor"):
            fit(**case)
        material = run["model"]["conductivity_W_mK"][0]
        material["axes"][2][2] = -1
        with self.assertRaisesRegex(ValueError,"orthonormal"):
            solve(run["model"])
