import unittest

import numpy as np

from benchmarks.window_gauge import case
from os_physics import solve
from os_physics.identify import solve as fit


class LoadMeter(unittest.TestCase):
    def test_rank_by_direction(self):
        meter = fit(**case("meter"))
        self.assertEqual(meter["rank"], 4)
        plans = meter["designs"]
        self.assertEqual(plans["lateral"]["rank"], 4)
        self.assertEqual(plans["axial"]["rank"], 5)
        self.assertGreater(plans["diagonal"]["parameter_std"][3], plans["axial"]["parameter_std"][3])
        both = fit(**case())
        np.testing.assert_allclose(both["estimates"], [-8e-6, 2e-5, 1.5/70e9, 70e9, 6e6])
        self.assertAlmostEqual(both["std"][3]/70e9, np.hypot(.01, 1e-6*70e9/6e6))
        self.assertLess(both["holdout_chi_square"], 1e-12)

    def test_patch_pressure_and_history(self):
        model = case()["experiments"][2]["model"]
        pane = model["case"]
        pane["thermal"].update(times_s=[0., 1.], initial_K=300.,
                               capacity_J_m3K=dict(glass=2e6), snapshot_indices=[0, 1])
        for order in (1, 2):
            pane["order"] = order
            result = solve(model)
            gauges = result["strain_gauges"]
            self.assertAlmostEqual(gauges["axial"]["stress_Pa"]/1e6, -6.)
            self.assertAlmostEqual(gauges["diagonal"]["strain"]*1e6, -3e6/70e3)
            self.assertEqual(result["snapshots"][0]["strain_gauges"], gauges)
        top = pane["anchors"]["top"]
        top["traction_Pa"] = [0., 0., 1.]
        with self.assertRaisesRegex(ValueError, "pressure_Pa"):
            solve(model)
        del top["traction_Pa"]
        del top["face"]
        top["point_m"] = [0., 0., .004]
        with self.assertRaisesRegex(ValueError, "point"):
            solve(model)

    def test_distinct_load_and_modulus(self):
        data = case()
        data["experiments"][2]["bindings"]["case/anchors/top/pressure_Pa"] = "modulus"
        with self.assertRaisesRegex(ValueError, "inconsistent physical role"):
            fit(**data)
