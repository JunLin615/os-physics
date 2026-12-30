import unittest

import numpy as np

from benchmarks.base_probe_arrival_clock import study
from benchmarks.base_probe_arrival_mass import study as nominal


class Clock(unittest.TestCase):
    def test_stationary_grid_and_moving_bounds(self):
        base = nominal(3)["rows"]
        fixed = study(3, 0, 2)["rows"]
        moving = study(3, 50, 16)["rows"]
        for row, zero, offsets in zip(base, fixed, moving, strict=True):
            for j, (point, box) in enumerate(zip(zero["windows"], offsets["windows"], strict=True)):
                np.testing.assert_allclose(point["nominal_m"], row["minus_reference_m"][j],
                                           atol=1e-16, rtol=0.)
                self.assertAlmostEqual(point["upper_m"], point["lower_m"], places=18)
                self.assertLessEqual(box["lower_m"], point["upper_m"])
                self.assertLessEqual(point["upper_m"], box["upper_m"])

    def test_extrapolation_blocked_on_last_gate(self):
        for edge in (64., 65.):
            result = study(3, edge, 4)
            self.assertAlmostEqual(result["last_margin_us"], 64.3546458764)
            for row in result["rows"]:
                self.assertIn("upper_m", row["windows"][-2])
                self.assertEqual("unresolved" in row["windows"][-1], edge == 65)
        for edge in (-1., 150., np.nan):
            with self.assertRaises(ValueError):
                study(3, edge)
