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

    def test_axis_error_and_observation_design(self):
        from benchmarks.tensor_axes import case
        fixed = fit(**case("fixed"))
        self.assertLess(fixed["chi_square"], 1e-12)
        self.assertAlmostEqual(fixed["holdout"][0]["error"], -.8*np.cos(np.deg2rad(80)))
        free = fit(**case("free"))
        self.assertEqual(free["rank"], 3)
        self.assertIsNone(free["std"])
        self.assertGreater(free["holdout"][0]["unresolved_mixed_sensitivity"], .01)
        joint = fit(**case())
        self.assertEqual(joint["fit_coordinates"], ["log"]*3+["rad"])
        np.testing.assert_allclose(joint["estimates"], [10, 2, 4, -np.pi/36])
        # theta = atan2(2*Kxy, Kxx-Kyy)/2, independent 0.02 uncertainty in each K entry
        angle = np.deg2rad(80)
        variance = (.02/8)**2*(np.cos(angle)**2+.5*np.sin(angle)**2)
        self.assertAlmostEqual(joint["std"][-1], np.sqrt(variance))
        self.assertAlmostEqual(joint["holdout"][0]["prediction_std"], np.sqrt(3)*.002)

    def test_orientation_conventions(self):
        from os_physics._conductivity import field
        m = dict(axes=np.eye(3), principal_W_mK=[1, 2, 3], rotvec_rad=[0, -np.pi/4, 0])
        np.testing.assert_allclose(field([m], 1)[0], [[2, 0, -1], [0, 2, 0], [-1, 0, 2]])
        for bad in ([0, 1], [0, 1, np.inf]):
            with self.assertRaisesRegex(ValueError, "rotvec_rad"):
                field([dict(m, rotvec_rad=bad)], 1)
        data = study()
        data["initial"]["along"] = 0.
        with self.assertRaisesRegex(ValueError, "positive"):
            fit(**data)
