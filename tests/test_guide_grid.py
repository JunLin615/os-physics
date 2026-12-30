import unittest

import numpy as np

from benchmarks.stop_line_time import guided_case, study
from os_physics import solve


class GuideGrid(unittest.TestCase):
    def test_uniform_release(self):
        # Uniform axial extension, nu = 0, no skew. All y DOFs translate
        # by -ny*p/G, so a P1 solution represents the field exactly.
        for g in (5.e12, 5.e14):
            out = study(skew_nm=0., load_N=0., panels=2, guide_N_m3=g)
            pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/g)
            expected = 4/3*.25*pressure*1.e-4
            np.testing.assert_allclose(np.mean(out["full_impulse_N_s"]), expected, rtol=1e-9)

    def test_half_guides(self):
        for band in ("upper", "lower"):
            case = guided_case(2, 1, 2, -.25, .5, 5.e14, band)
            result = solve(case)
            patch, = result["foundation_resultants"]
            self.assertAlmostEqual(patch["area_m2"], 5e-5)
            self.assertAlmostEqual(patch["force_N"][1], -result["stop_resultants"][0]["force_N"][1])
        with self.assertRaises(ValueError):
            guided_case(2, 1, 3, -.25, .5, 5.e14, "upper")
