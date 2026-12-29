import unittest

import numpy as np
from benchmarks.common_datum import case
from os_physics import solve
from os_physics.identify import solve as identify


class CommonDatum(unittest.TestCase):
    def test_independent_temperature(self):
        naive = identify(**case("ignored"))
        self.assertGreater(naive["holdout"][1]["error"],18.)
        self.assertLess(naive["holdout"][1]["between_std"],.3)
        fit = identify(**case())
        self.assertAlmostEqual(fit["estimates"][2], .25, places=4)
        self.assertLess(abs(fit["holdout"][1]["error"]), .4)
        self.assertAlmostEqual(fit["std"][2], np.hypot(.01,.005), places=6)

    def test_linear_limit(self):
        # Constant E and affine L give F = -EA alpha (T - bias - m)/L(m).
        # An unknown section absorbs changes in L(m) at fixed m + bias.
        req = case()
        del req["curve_variants"]
        req["initial"]["bias"] = -.25
        req["experiments"] = req["experiments"][:3]
        for run in req["experiments"]:
            t = float(run["name"][:-1])
            model = run["model"]
            model["csv_text"] = "T_K,E_Pa,length_ratio\n80,1e10,0.9997\n95,1e10,1\n110,1e10,1.0003"
            model["restraint"]["final_K"] = [t-.25]
            run["observations"][0] = dict(path="restraint/reaction_N/0", value=-20*(t-95), sigma=.5)
        fit = identify(**req)
        self.assertEqual(fit["rank"],3)
        self.assertAlmostEqual(fit["estimates"][2],-.25)
        self.assertAlmostEqual(fit["std"][2],np.hypot(.01,.005))
        req["experiments"][1]["observations"].pop()
        unanchored = identify(**req)
        self.assertEqual(unanchored["rank"],2)
        self.assertIsNone(unanchored["std"])

    def test_domain(self):
        model = case()["experiments"][0]["model"]
        for bias in (True,4.,-40.):
            model["restraint"]["thermometer_bias_K"] = bias
            with self.assertRaises(ValueError):
                solve(model)
        model["restraint"]["thermometer_bias_K"] = .25
        self.assertEqual(solve(model)["restraint"]["corrected_K"],[83.])
