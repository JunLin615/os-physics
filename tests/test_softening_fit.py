import unittest

import numpy as np

from benchmarks.softening_fit import case
from os_physics.identify import solve


class MaterialSlopes(unittest.TestCase):
    def test_two_full_rank_solutions(self):
        swapped = solve(**case("swapped"))
        self.assertEqual(swapped["rank"], 2)
        np.testing.assert_allclose(swapped["estimates"], [.004, -1.2e-7])
        for trial in swapped["profiles"]["b"]:
            self.assertLess(trial["chi_square"], 1e-12)
        self.assertAlmostEqual(swapped["holdout"][-1]["error"]*1e9, -625.)
        resolved = solve(**case())
        np.testing.assert_allclose(resolved["estimates"], [-.006, 8e-8])
        self.assertGreater(resolved["profiles"]["b"][1]["delta_chi_square"], 2400.)
        self.assertAlmostEqual(resolved["holdout"][0]["error"]*1e9, 0.)

    def test_principal_slope_and_role_mismatch(self):
        data = case()
        run = data["experiments"][0]
        run["bindings"]["structure/materials/0/alpha_per_K"] = "b"
        with self.assertRaisesRegex(ValueError, "inconsistent physical role"):
            solve(**data)
        data = case()
        del data["profiles"]
        for run in data["experiments"]:
            mat = run["model"]["structure"]["materials"][0]
            mat.pop("alpha_per_K", None)
            mat["principal_expansion"] = dict(axes=np.eye(3).tolist(), alpha_per_K=[1e-5]*3)
            mat["alpha_law"]["slope_per_K2"] = [0.]*3
            run["bindings"] = {"structure/materials/0/stiffness_law/slope_per_K": "b",
                               "structure/materials/0/alpha_law/slope_per_K2/2": "c"}
        np.testing.assert_allclose(solve(**data)["estimates"], [-.006, 8e-8])
