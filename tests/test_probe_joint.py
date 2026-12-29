import unittest

import numpy as np

from benchmarks.probe_joint import study
from os_physics.identify import solve


class ProbeJoint(unittest.TestCase):
    def test_independent_pulses(self):
        result = solve(**study())
        self.assertEqual(result["units"], ["J/K", "W/K", "W/K"])
        self.assertEqual(result["rank"], 3)
        np.testing.assert_allclose(result["estimates"], [.4, .2, .01], rtol=1e-7)
        self.assertLess(max(abs(r["error"]) for r in result["holdout"]), 1e-7)

    def test_missing_path(self):
        result = solve(**study(.01, False))
        self.assertGreater(result["chi_square"], 50)
        self.assertGreater(result["holdout"][1]["error"], .5)

    def test_fixed_capacity(self):
        data = study()
        data["experiments"][0]["model"]["fixed_K"] = {"1": 300.}
        with self.assertRaisesRegex(ValueError, "prescribed"):
            solve(**data)

    def test_changed_node_order(self):
        data = study(0., False)
        run = data["experiments"][1]
        run["model"]["capacity_J_K"].reverse()
        for pair in run["model"]["extra_power_W"]:
            pair.reverse()
        run["bindings"] = {"capacity_J_K/0": "C", "links/0/2": "G"}
        for row in run["observations"]:
            row["path"] = row["path"][:-1]+"0"
        result = solve(**data)
        np.testing.assert_allclose(result["std"], [.005857, .005511], rtol=.001)
