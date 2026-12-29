import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_tolerance import compare


class CrossedSettings(unittest.TestCase):
    def test_known_contrasts(self):
        def trace(initial, method, tol, steps):
            a, b = int(tol < 1e-7), int(steps > 1)
            x = 2*a-3*b+5*a*b
            hold = dict(end_K=[300+x, 300-2*x], cumulative_inward_J=x,
                        area_m2=0., hot=dict(duration_s=[4+x, 4.25+x]))
            return dict(holds=[hold])
        with patch("benchmarks.shoe_tolerance.trace", trace):
            runs = compare([], crossed=True)
        self.assertEqual(len(runs), 8)
        for run in runs[3::4]:
            row = run["holds"][0]
            self.assertEqual(row["cap_change"]["inward_J"], 2)
            self.assertEqual(row["tolerance_change"]["inward_J"], 7)
            self.assertEqual(row["interaction"]["max_abs_end_K"], 10)
            self.assertEqual(row["interaction"]["hot_s"], [4.5, 5.5])

    def test_partial_branch(self):
        def rates(rise, bath):
            if bath > 300:
                raise RuntimeError("warm failed")
            return np.zeros_like(rise), 0., 0.
        with patch("benchmarks.shoe_face_rates.rates", return_value=rates):
            runs = compare([300.]*8, crossed=True)
        for run in runs:
            self.assertEqual(run["unresolved"], "warm failed")
            self.assertEqual(len(run["holds"]), 1)
        self.assertEqual(runs[-1]["holds"][0]["interaction"]["max_abs_end_K"], 0.)
