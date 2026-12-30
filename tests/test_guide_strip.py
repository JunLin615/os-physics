import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.guide_band import study
from os_physics import solve


class Strip(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())

    def test_whole_end(self):
        case = dict(self.case, guide_z_m=[0, .01], load_N=0., skew_m=0., degree=1, panels=2)
        pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/5e14)
        expected = 4/3*.25*pressure*1e-4
        for it in (1, 40):
            out = solve(dict(case, iterations=it))
            lo, hi = out["impulse_N_s"]
            self.assertLessEqual(lo-1.e-14, expected)
            self.assertGreaterEqual(hi+1.e-14, expected)
            if it == 1:
                self.assertGreater(out["max_residual_compliance_J"], 1e-15)
            else:
                np.testing.assert_allclose([lo, hi], expected, rtol=1e-6)

    def test_strip_quadrature(self):
        for name, z in (("upper", [.005,.01]), ("lower", [0., .005])):
            result = solve(dict(self.case, guide_z_m=z))
            estimate = study(band=name)
            self.assertLess(result["detached_end_upper_m"], 0.)
            for bounds, value in ((result["impulse_N_s"], estimate["impulse_N_s"]),
                                  (result["offset_m"][1], estimate["offset_m"][1])):
                self.assertLess(bounds[0], value)
                self.assertGreater(bounds[1], value)
                self.assertGreater(bounds[0]*bounds[1], 0.)

    def test_no_detached_tail_claim(self):
        out = solve(dict(self.case, half_window_s=.01, degree=2))
        self.assertGreater(out["detached_end_upper_m"], 0.)
        self.assertEqual(out["time_range_s"], [-.01,.01])

    def test_invalid(self):
        for args in (dict(guide_z_m=[.01, .01]), dict(guide_z_m=[-.1,.01]),
                     dict(guide_N_m3=0.), dict(pixels=0), dict(iterations=True)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **args))
