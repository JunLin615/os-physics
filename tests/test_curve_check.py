import unittest

import numpy as np

from benchmarks.curve_check import case
from benchmarks.aluminum_mount import case as assembly
from benchmarks.cell_reference import case as calibration
from os_physics import solve
from os_physics.identify import solve as identify


class CurveCheck(unittest.TestCase):
    def test_assembly(self):
        checked = identify(**calibration())
        for local in (False, True):
            model = case(local)
            result = solve(model)
            check = result["restraint"]["check"]
            steps = np.array([check[k] for k in ("modulus_N","mount_length_N","final_length_N")])
            np.testing.assert_allclose(steps.sum(axis=0), check["error_N"])
            if not local:
                self.assertAlmostEqual(check["indication_error_N"][0], checked["holdout"][1]["error"])
                np.testing.assert_allclose(steps[:,0], [.24847521,1.04241042,.96842052], atol=1e-7)
            for i, temp in enumerate(model["restraint"]["final_K"]):
                self.assertNotIn(temp, result["temperature_K"])
                mesh = assembly(95.,temp)
                mesh["structure"]["materials"] = [result["mechanics"]["assembly_material"]]
                reaction = solve(mesh)["structure"]["reaction_N"]
                load = sum(reaction[j][0] for j in mesh["observe"])
                reference = check["reference_N"][i]
                def indication(f):
                    return 1.01*f-2e-6*f*f-1.5
                self.assertAlmostEqual(indication(load)-indication(reference),
                                       check["indication_error_N"][i], places=7)

    def test_range(self):
        result = solve(case(True,1090.5))["restraint"]
        self.assertGreater(result["margin_N"][0], 0.)
        self.assertLess(result["check"]["reference_margin_N"][0], 0.)
        self.assertIsNone(result["check"]["indication_error_N"][0])
        self.assertAlmostEqual(result["check"]["indication_error_N"][1], -.43145, places=5)
        with self.assertRaisesRegex(ValueError, "range"):
            solve(case(False,1090.5))

    def test_limits(self):
        model = case()
        model["restraint"]["check"]["mount_length_ratio"][0] = 0.
        with self.assertRaisesRegex(ValueError, "positive"):
            solve(model)
