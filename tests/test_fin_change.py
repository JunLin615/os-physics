import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Matched(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_pair.json").read_text())
        self.case.update(compare_point=True,clock_Hz=100,tip_pairs=2,width_pairs=16)

    def test_lossless_ramp(self):
        data = dict(self.case, times_s=[0,1,5,12],near_K=[300,301,305,312],
                    length_m=1.,position_m=.5,diffusivity_m2_s=1.,loss_per_s=0.,
                    near_width_m=.4, clock_Hz=1, width_pairs=128,tip_pairs=18, near_error_K=0.)
        # For a late unit ramp the solution is t plus a quadratic
        # (unit second derivative), up to exponentially small modes.
        for width in [.2,.6,.8]:
            row = solve(dict(data,far_width_m=width))["point_comparison"]
            expected = (width**2-.4**2)/24
            self.assertAlmostEqual(row["matched_change_K"][-1],expected,places=10)
            self.assertAlmostEqual(row["mean_delay_bound_s"],abs(expected))
            key = "nominal_lower_K" if width < .4 else "nominal_upper_K"
            self.assertAlmostEqual(row[key][-1],expected)

    def test_transfer_and_error(self):
        data = dict(self.case,times_s=[0,.5,1.,2.,5.,10.,20.],near_K=[302,303,304,305,302,300,299])
        for width in [.001,.003]:
            row = solve(dict(data,far_width_m=width))["point_comparison"]
            change = np.array(row["matched_change_K"])
            radius = np.array(row["matched_radius_K"])
            self.assertTrue(np.all(change >= row["nominal_lower_K"]-radius))
            self.assertTrue(np.all(change <= row["nominal_upper_K"]+radius))
            self.assertLess(row["input_radius_K"],.001)
            shifted = (np.array(data["near_K"])+.01*(-1.)**np.arange(7)).tolist()
            other = solve(dict(data,far_width_m=width,near_K=shifted,near_error_K=0.))["point_comparison"]
            delta = abs(change-other["matched_change_K"])
            self.assertTrue(np.all(delta <= radius+other["matched_radius_K"]))

    def test_equal(self):
        row = solve(dict(self.case, far_width_m=.002))["point_comparison"]
        self.assertEqual(row["delayed"],"neither")
        self.assertFalse(any(row["matched_change_K"]+row["matched_radius_K"]))
        with self.assertRaises(ValueError):
            solve(dict(self.case,compare_point=1))
