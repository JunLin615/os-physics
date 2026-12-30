import unittest

import numpy as np

from benchmarks.solid_compatible import audit, reference


class Compatible(unittest.TestCase):
    def test_plane_moments(self):
        np.testing.assert_allclose(reference(False)["mean_m"], [5e-7,5e-7,2.2e-7])
        np.testing.assert_allclose(reference(True)["mean_rad"], [-5e-5,1e-4,0])

    def test_quadratic(self):
        result = audit(1, 2)
        self.assertLess(result["peak_node_error_m"], 1e-18)
        self.assertLess(result["peak_centroid_stress_Pa"], 1e-5)
        for kind in ("solved", "interpolated"):
            for row in result[kind].values():
                self.assertLess(abs(row["final_rms_m"]), 1e-18)
                self.assertLess(abs(row["mean_strain"]), 1e-15)
                self.assertLess(max(map(abs, row["mean_m"])), 1e-18)
                self.assertLess(max(map(abs, row["mean_rad"])), 1e-15)

    def test_linear(self):
        result = audit(1, 1)
        top = result["interpolated"]["top"]
        self.assertLess(abs(top["mean_strain"]), 1e-16)
        self.assertAlmostEqual(top["mean_m"][2]*1e9, -220.)
        self.assertGreater(result["solved"]["top"]["mean_m"][2]*1e9, 220.)
