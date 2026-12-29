import unittest
import numpy as np

from benchmarks.probe_direction import case
from benchmarks.fluid_audit import study
from os_physics.calorimetry import solve


class ProbeDirection(unittest.TestCase):
    def test_analytic(self):
        result = solve(**case())
        self.assertAlmostEqual(result["total_J"],.012281)
        data = result["fluid_study"]
        for row in data["samples"]:
            c = row["probe_shifts"]["common_K"]
            d = row["probe_shifts"]["outlet_K"][1]
            # h(300+x) = 1000 x + 5 x² up to an arbitrary constant.
            # 8 g outlet, 4 g per feed. Ramp mean d/2, mean square d²/3.
            expected = .012281+.0364*c+.008*((1104.55+10*c)*d/2+5*d*d/3)
            self.assertAlmostEqual(sum(row["coolant_J"]),expected)
        self.assertEqual(data["direction"]["positive_probability"],[0,1,.5])
        self.assertEqual(data["direction"]["negative_probability"],[1,0,.5])
        lower = data["adjusted_direction"]["negative_probability_lower_bound"]
        self.assertGreater(lower[0],.99)
        self.assertLess(lower[-1],.01)

    def test_components(self):
        for mode,sigma in [("relative",.088364),("common",.0364),("nominal",0)]:
            data = case(mode)
            data["fluid_study"]["deadband_J"] = .2
            result = solve(**data)["fluid_study"]
            self.assertAlmostEqual(result["coolant"]["total_std_J"],sigma)
            self.assertEqual(result["direction"]["unresolved_probability"],[0,0,1])

    def test_constant_and_lag(self):
        data = study(1,1)
        data.pop("model")
        data.pop("aggregate_model")
        data["outlet"]["csv_text"] = "s,v\n0,300\n2,300"
        data["outlet"]["response_s"] = .5
        data["fluid_study"]["deadband_J"] = .01
        for row in data["fluid_study"]["samples"]:
            row["fluid"]["csv_text"] = "T_K,cp_J_kgK\n290,1000\n320,1000"
            row["probe_shifts"] = dict(common_K=2)
        data["fluid_study"]["samples"][1]["probe_shifts"]["outlet_K"] = [0,2]
        result = solve(**data)["fluid_study"]
        np.testing.assert_allclose(result["samples"][0]["coolant_J"],0)
        np.testing.assert_allclose(result["samples"][1]["coolant_J"],[1,2])
        self.assertEqual(result["direction"]["unresolved_probability"],[.5,.5,.5])

    def test_named(self):
        data = case("nominal")
        row = data["fluid_study"]["samples"][0]
        row["probe_shifts"] = dict(feeds_K={"cold supply":1.})
        result = solve(**data)["fluid_study"]
        self.assertAlmostEqual(result["coolant"]["total_mean_J"],.012281-.004*1005)
        for bad in [dict(feeds_K={"other":1}),dict(common_K=[1]),dict(outlet_K=-100)]:
            row["probe_shifts"] = bad
            with self.assertRaisesRegex(ValueError,"fluid sample 0"):
                solve(**data)
