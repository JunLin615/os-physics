import json
import math
from fractions import Fraction
from pathlib import Path
import unittest

from os_physics import solve


class Bracket(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1] /
                                "examples/monitor_bracket.json").read_text())

    def test_unequal(self):
        out = solve(self.case)
        self.assertAlmostEqual(out["indicated_rad"]*1e6, -7/11)
        self.assertAlmostEqual(out["radius_rad"]*1e6, .8751515151515152)
        self.assertLess(out["interval_rad"][0], 0)
        self.assertGreater(out["interval_rad"][1], 0)
        # Uniform on [.2, .5], even though split into two masses.
        self.assertAlmostEqual(out["centroids_s"][1], .35)
        self.assertAlmostEqual(out["latest_available_s"], .601)

    def test_affine_and_tight_quadratic(self):
        # z=t²/2, z'=t. Disjoint supports make the kernel nonnegative.
        self.case.update(baseline_m=1, acceleration_m_s2=1, speed_m_s=5,
                         local_error_m=[0]*3, differential_bias_m=0, jitter_s=[0]*3,
                         shutters=[[[0, 0, 1]], [[1, 2, 1]], [[4, 4, 1]]],
                         readings_m=[1, 4, 9])
        self.assertEqual(solve(self.case)["interval_rad"][0] +
                         solve(self.case)["interval_rad"][1], 0)
        self.case["readings_m"] = [0, 7/6, 8]
        row = solve(self.case)
        self.assertEqual(row["indicated_rad"], float(Fraction(3)-Fraction(7/6)))
        l, h = row["kernel_area_s2"]
        self.assertLessEqual(l, Fraction(11, 6))
        self.assertGreaterEqual(h, Fraction(11, 6))

    def test_sign_change(self):
        # Symmetric. Left half K=-t²/8 + (t-7/8)+/2 crosses at 2-sqrt(.5).
        self.case.update(shutters=[[[.875, .875, 1]], [[0, 4, 1]], [[3.125, 3.125, 1]]],
                         jitter_s=[0]*3)
        def primitive(t):
            return -t**3/24+max(t-.875, 0)**2/4
        area = 2*(primitive(2)-2*primitive(2-math.sqrt(.5)))
        prev = math.inf
        for depth in (0, 4, 12, 14):
            l, h = solve(dict(self.case, depth=depth))["kernel_area_s2"]
            self.assertLessEqual(l, area)
            self.assertGreaterEqual(h, area)
            self.assertLess(h-l, prev)
            prev = h-l
        self.assertLess(prev, 1e-8)

    def test_invalid(self):
        for change in (dict(depth=True), dict(jitter_s=[.001]*3), dict(baseline_m=0),
                       dict(local_error_m=[-1]*3), dict(shutters=[[[1, 1, 1]]]*3),
                       dict(shutters=[[[0, 1, 0]]]*3), dict(readings_m=[0, 1])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
