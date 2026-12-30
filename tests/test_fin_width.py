import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class AxialAverage(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_width.json").read_text())

    def test_point_control(self):
        row = solve(self.case)
        probe = self.case["thermometer"]
        zero = solve(dict(self.case, thermometer=dict(probe,width_m=0)))
        del probe["width_m"]
        self.assertEqual(zero,solve(self.case))
        self.assertEqual(row["temperature_K"],zero["temperature_K"])
        self.assertGreater(row["thermometer"]["indicated_K"][4]
                           -zero["thermometer"]["indicated_K"][4],.036)
        self.assertLess(row["thermometer"]["truncation_K"][4],3e-8)

    def test_position_integral(self):
        d = self.case["position_m"]
        self.case.update(ambient_K=[300,300,301,302,303,302,300], ambient_modes=26,
                         boundary_lag_s=.13)
        sensor = self.case["thermometer"]
        sensor["modes"] = 32
        width = sensor["width_m"]
        def values(case):
            y = solve(case)["thermometer"]
            return np.r_[y["indicated_K"],y["interval_mean_K"],y["contrasts"][0]["difference_K"]]
        x, weights = np.polynomial.legendre.leggauss(18)
        for loss in [0., .04, 100.]:
            self.case["loss_per_s"] = loss
            found = values(self.case)
            points = [values(dict(self.case,position_m=d+v*width/2,
                                  thermometer=dict(sensor,width_m=0))) for v in x]
            np.testing.assert_allclose(found,weights @ points/2,atol=3e-11,rtol=0)

    def test_tail_against_fine(self):
        self.case.update(initial_error_K=0,boundary_error_K=0,boundary_lag_s=.5)
        probe = self.case["thermometer"]
        for loss in [0.,.04,300.]:
            self.case["loss_per_s"] = loss
            fine = solve(self.case)["thermometer"]
            coarse = solve(dict(self.case, thermometer=dict(probe,modes=12)))["thermometer"]
            for key, radius in [("indicated_K","radius_K"),("interval_mean_K","interval_radius_K")]:
                gap = abs(np.array(coarse[key])-fine[key])
                self.assertTrue(np.all(gap <= np.array(coarse[radius])+fine[radius]+1e-12))

    def test_edge_error(self):
        self.case.update(indication_error_K=.03, boundary_lag_s=.5,ambient_error_K=.1)
        self.case["thermometer"].update(window_rate_ppm=10,window_shift_s=.01)
        row = solve(self.case)
        sensor = row["thermometer"]
        self.assertGreater(sensor["indication_field_radius_K"][-1],row["indication_radius_K"][-1])
        self.assertGreater(sensor["contrasts"][0]["clock_radius_K"],0.)
        for width in [-.1,.014,True]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,thermometer=dict(self.case["thermometer"],width_m=width)))
