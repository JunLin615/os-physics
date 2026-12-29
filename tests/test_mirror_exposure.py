from math import sqrt
from unittest import TestCase

from benchmarks.mirror_exposure import cycle
from os_physics import solve


class Exposure(TestCase):
    def test_reversal(self):
        case = cycle()
        case["thermal"]["snapshot_indices"] = [1,3,0,2]
        result = solve(case)["anchors"]["left"]
        original = result["mirror_history"][0]
        rms = original["residual_rms_m"]
        slope = original["path_gradient"][0]
        full,half,wide = result["mirror_exposures"]
        self.assertLess(full["mean_shape_rms_m"],1e-20)
        self.assertAlmostEqual(full["shape_variation_rms_m"]/rms,1/sqrt(3))
        self.assertAlmostEqual(full["gradient_covariance"][0][0]/slope**2,1/3)
        self.assertAlmostEqual(half["mean_path_gradient"][0]/slope,.5)
        self.assertAlmostEqual(half["shape_variation_rms_m"]/rms,1/sqrt(12))
        self.assertAlmostEqual(half["mean_shape_rms_m"]/rms,.5)
        self.assertAlmostEqual(half["instantaneous_shape_rms_m"]/rms,1/sqrt(3))
        self.assertEqual(wide["segments"],3)
        self.assertAlmostEqual(wide["piston_std_m"]/abs(original["piston_m"]),sqrt(11/24))

    def test_span(self):
        case = cycle()
        case["thermal"]["snapshot_indices"] = [1,2]
        with self.assertRaisesRegex(ValueError,"span"):
            solve(case)
        del case["thermal"]["snapshot_indices"]
        with self.assertRaisesRegex(ValueError,"snapshot"):
            solve(case)
