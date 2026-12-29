import unittest

import numpy as np

from benchmarks.gauge_drift import case
from benchmarks.gauge_placement import case as placement
from os_physics import solve
from os_physics.identify import solve as fit


class GaugeDrift(unittest.TestCase):
    def test_calibration_and_covariance(self):
        partial = fit(**case(False))
        self.assertEqual(partial["rank"], 2)
        free, locked = partial["holdout"]
        self.assertLess(free["unresolved_mixed_sensitivity"], 1e-12)
        self.assertGreater(locked["unresolved_mixed_sensitivity"], 9e-6)
        result = fit(**case())
        self.assertEqual(result["fit_coordinates"][1], "microstrain")
        np.testing.assert_allclose(result["estimates"], [20e-6, 3e-6, -2e-6])
        A = np.array([[0,1,0],[5,1,5],[10,1,10],[0,1,10]])
        np.testing.assert_allclose(result["covariance"], 1e-12*np.linalg.inv(A.T @ A),
                                   atol=1e-21, rtol=1e-7)
        for row in result["holdout"]:
            self.assertLess(abs(row["error"]), 1e-15)

    def test_local_limits(self):
        data = placement(0.)
        spec = data["strain_gauges"]["axial"]
        cal = dict(source="test",zero_strain=-1e-6,drift_per_K=2e-6,range_delta_K=[7.,13.])
        spec["calibration"] = cal
        out = solve(data)["fields"]["structure"]["strain_gauges"]["axial"]
        self.assertAlmostEqual(1e6*(out["indicated_strain"]-out["strain"]), 19)
        # A 10 K mean is inside the range, but one edge reaches 13 K.
        cal["range_delta_K"] = [7.,12.9]
        with self.assertRaisesRegex(ValueError, "range_delta_K"):
            solve(data)
        cal["source"] = ""
        with self.assertRaisesRegex(ValueError, "source"):
            solve(data)

    def test_mixed_roles(self):
        data = case()
        data["experiments"][0]["bindings"]["structure/strain_gauges/grid/calibration/drift_per_K"] = "alpha"
        with self.assertRaisesRegex(ValueError, "inconsistent physical role"):
            fit(**data)
