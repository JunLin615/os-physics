from copy import deepcopy
import math
import unittest

import numpy as np

from benchmarks.fluid_audit import study
from os_physics.calorimetry import solve


class FluidAudit(unittest.TestCase):
    def test_grids(self):
        case = study(8,4)
        original = deepcopy(case)
        data = solve(**case)
        self.assertEqual(case,original)
        self.assertEqual(data["model_steps"],[4,4])
        # Inventory enthalpy follows a scalar BE recurrence independent of cp.
        exact_be = 10.5*(1-(1.25)**-np.arange(1,9))
        predicted = exact_be.reshape(2,4).mean(axis=1)
        for sample in data["fluid_study"]["samples"]:
            np.testing.assert_allclose(sample["predicted_J"],predicted)
        self.assertAlmostEqual(data["fluid_study"]["predicted_minus_log"]["total_std_J"],
                               .02*data["total_J"])
        exact = 10.5*(1+math.exp(-2))
        coarse = solve(**study(4,2))
        self.assertLess(abs(data["total_J"]-exact),.26*abs(coarse["total_J"]-exact))
        self.assertLess(abs(sum(predicted)-exact),.55*abs(sum(coarse["predicted_J"])-exact))

    def test_common_error(self):
        case = study(1,2)
        case["outlet"]["csv_text"] = "s,v\n0,310\n2,310"
        case["model"].update(fixed_K={"0":310},initial_K=[310])
        data = solve(**case)["fluid_study"]
        self.assertAlmostEqual(data["predicted"]["total_std_J"],.42)
        self.assertAlmostEqual(data["coolant"]["total_std_J"],.42)
        self.assertAlmostEqual(data["predicted_minus_log"]["total_std_J"],0)
        case.pop("model")
        case.pop("aggregate_model")
        self.assertEqual(data["coolant"],solve(**case)["fluid_study"]["coolant"])

    def test_invalid(self):
        case = study(1,2)
        with self.assertRaisesRegex(ValueError,"boundary"):
            solve(**dict(case,times_s=[0,.6,2]))
        case["model"]["coolant_streams"][0]["fluid"] = dict(case["fluid"],source="other")
        with self.assertRaisesRegex(ValueError,"identical nominal"):
            solve(**case)
        case = study(1,2)
        case["fluid_study"]["samples"][1]["fluid"]["csv_text"] = "T_K,cp_J_kgK\n290,900\n302,920"
        with self.assertRaisesRegex(ValueError,"fluid sample 1"):
            solve(**case)
