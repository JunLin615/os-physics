import json
import math
from pathlib import Path
import unittest

from os_physics import solve


class Shutter(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/shutter.json").read_text())

    def test_common_with_clock_offset(self):
        same, offset, cycle = solve(self.case)["exposures"]
        self.assertAlmostEqual(same["reading_rad"], 0, 17)
        self.assertAlmostEqual(offset["difference_m"], (4/math.pi-.25)*1e-6, 17)
        self.assertAlmostEqual(cycle["reading_rad"], math.atan(-2.5e-6), 17)

    def test_quadrature_and_clipped_knot(self):
        row = solve(dict(self.case, near=dict(tones=[[1, 0, 1]]),
                         far=dict(times_s=[0, 1, 2], z_m=[0, 1, 0]),
                         windows_s=[[0, .5, .5, 1.5]]))["exposures"][0]
        self.assertAlmostEqual(row["near_m"], -2/math.pi)
        self.assertAlmostEqual(row["far_m"], .75)

    def test_reject_missing_coverage(self):
        for near in (dict(times_s=[0, .05], z_m=[0, 1]), {},
                     dict(times_s=[0, 0], z_m=[0, 1]), dict(tones=[[-1, 0, 1]])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, near=near))
