from copy import deepcopy
import unittest

import numpy as np

from benchmarks.aluminum_mount import case, compare, table
from os_physics import solve


class Mount(unittest.TestCase):
    def test_change_of_reference(self):
        for mount, final in [(93.,117.), (107.,83.), (93.,93.), (80.,120.)]:
            data = case(mount, final)
            saved = deepcopy(data)
            result = solve(data)["structure"]
            self.assertEqual(data, saved)
            fit = solve(dict(table(), reference_K=mount))["mechanics"]["material"]
            data["structure"]["materials"] = [fit]
            ref = solve(data)["structure"]
            np.testing.assert_allclose(result["reaction_N"], ref["reaction_N"], atol=1e-8)
            np.testing.assert_allclose(result["displacement_m"], ref["displacement_m"], atol=1e-15)
        self.assertAlmostEqual(compare(93.,93.)["fitted_N"], 0.)
        self.assertAlmostEqual(compare(93.,117.)["error_N"], 1.081161, places=5)
        self.assertAlmostEqual(compare(107.,83.)["error_N"], -1.128318, places=5)

    def test_limits(self):
        for data in (case(79.,100.), case(108.,121.)):
            with self.assertRaisesRegex(ValueError, "range"):
                solve(data)
        data = case()
        material = data["structure"]["materials"][0]
        material["alpha_per_K"] = -.5
        material["alpha_law"]["slope_per_K2"] = .1
        with self.assertRaisesRegex(ValueError, "positive"):
            solve(data)
        del material["alpha_law"]
        with self.assertRaisesRegex(ValueError, "curve_reference_K"):
            solve(data)
