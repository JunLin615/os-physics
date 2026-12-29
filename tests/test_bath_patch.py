import unittest

import numpy as np

from benchmarks.bath_patch import calibration, model
from os_physics import identify, solve


class PatchTests(unittest.TestCase):
    def test_warm_area_mean(self):
        for order in (1, 2):
            case = model(2,order,"xyz",305,40000)
            # Stretch the final column so surface triangles have unequal area.
            for xyz in case["structure"]["nodes_m"]:
                if xyz[0] > .0005:
                    xyz[0] = .0012
            result = solve(case)["structure"]
            patch = result["foundation_resultants"][0]
            self.assertAlmostEqual(patch["area_m2"], 1.2e-6, places=16)
            np.testing.assert_allclose(patch["mean_displacement_m"], [8e-8,0,-2e-8], atol=1e-17)
            self.assertLess(result["displacement_m"][0][0], 3e-8)

    def test_patch_observations(self):
        result = identify.solve(**calibration())
        np.testing.assert_allclose(result["estimates"], [2e12,5e11])
        self.assertLess(result["holdout_chi_square"], 1e-12)
