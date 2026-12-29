import unittest

import numpy as np

from benchmarks.expansion_fit import case
from os_physics.identify import solve


class ExpansionFit(unittest.TestCase):
    def test_independent_modulus_evidence(self):
        locked = solve(**case(False))
        self.assertEqual(locked["rank"], 1)
        self.assertIsNone(locked["std"])
        self.assertGreater(locked["holdout"][-1]["unresolved_mixed_sensitivity"], 1e-8)
        both = solve(**case())
        self.assertEqual(both["units"], ["Pa", "1/K"])
        np.testing.assert_allclose(both["estimates"], [70e9, -2e-6])
        # E from compression, alpha proportional to force divided by E.
        rel = 1e-9/(.01*1e6/70e9)
        da = np.hypot(.01, rel)*2e-6
        np.testing.assert_allclose(both["std"], [70e9*rel, da])
        self.assertAlmostEqual(both["covariance"][0][1], 70e9*2e-6*rel**2)
        self.assertAlmostEqual(both["holdout"][0]["prediction_std"]*1e9, np.hypot(.2e9*da, 1.))

    def test_scalar_expansion_and_signed_profile(self):
        data = case()
        for run in data["experiments"]:
            m = run["model"]["structure"]["materials"][0]
            m.pop("principal_expansion", None)
            m["alpha_per_K"] = 0.
            if "axial" in run["bindings"].values():
                del run["bindings"]["structure/materials/0/principal_expansion/alpha_per_K/2"]
                run["bindings"]["structure/materials/0/alpha_per_K"] = "axial"
        data["initial"]["axial"] = 0.
        result = solve(**data, profiles={"axial": [-2e-6, 0.]})
        np.testing.assert_allclose(result["estimates"], [70e9, -2e-6])
        self.assertAlmostEqual(result["profiles"]["axial"][1]["delta_chi_square"], 1e4)
