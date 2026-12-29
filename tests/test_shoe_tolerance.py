import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_tolerance import compare, trace, hot_time


class BathTime(unittest.TestCase):
    def test_unresolvable_tail(self):
        def sol(t):
            return np.zeros((2, len(t)))
        sol.ts = [0., 1., np.nextafter(1., 2.)]
        report = hot_time(sol, 7, 20)
        self.assertEqual(report["duration_s"], [0., np.spacing(1.)])
        self.assertEqual(report["narrow_steps"], 1)

    def test_exact_relaxation(self):
        # Identical uncoupled nodes with tau = 0.01 s. A 330 K
        # initial state cools through 320 K at tau*log(4/3).
        def rates(rise, bath):
            derivative = (bath-300-rise)*100
            return derivative, derivative.sum(), 0.
        with patch("benchmarks.shoe_face_rates.rates", return_value=rates):
            runs = compare([330.]*8, hold_s=.01)
        for run in runs:
            self.assertEqual(len(run["holds"]), 3)
            row = run["holds"][0]
            self.assertAlmostEqual(row["end_K"][0], 290+40/np.e, places=4)
            self.assertAlmostEqual(np.mean(row["hot"]["duration_s"]), .01*np.log(4/3), places=7)
            self.assertEqual(row["hot"]["degree"], 3 if run["method"] == "Radau" else 7)
            if run is not runs[-1]:
                lo, hi = row["minus_fine_Radau"]["hot_s"]
                self.assertLessEqual(lo, hi)
                self.assertLess(max(abs(lo), abs(hi)), 1e-7)

    def test_insulated_failure_after_switch(self):
        def rates(rise, bath):
            if bath > 300:
                raise RuntimeError("warm failed")
            return rise*0, 0., 0.
        with patch("benchmarks.shoe_face_rates.rates", return_value=rates):
            runs = compare([300.]*8)
        for run in runs:
            self.assertEqual(run["unresolved"], "warm failed")
            self.assertEqual(len(run["holds"]), 1)
            self.assertEqual(run["holds"][0]["hot"]["duration_s"], [0., 0.])
        with self.assertRaises(ValueError):
            trace([300.]*8, "RK45", 1e-7, 1)
