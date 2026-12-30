import unittest

import numpy as np

from benchmarks.panel_save_plan import plan, emit, weight
from os_physics import solve


class SavePlan(unittest.TestCase):
    def test_kernel_lag_extremum(self):
        # For a gate starting at 2 and ending at 4 the best lag at s=1
        # is 2/log(3), strictly inside [1, 3].
        exact = (3**(-.5)-3**(-1.5))/2
        self.assertAlmostEqual(weight(0., 1., (2., 4.), (1., 3.)), exact)
        self.assertLess(weight(0., 1., (2., 4.), (1., 1.)), exact)
        self.assertLess(weight(0., 1., (2., 4.), (3., 3.)), exact)
        self.assertEqual(weight(4., 5., (2., 4.), (1., 3.)), 0.)

    def test_planned_windows(self):
        report = plan(12, 7, 4, intervals=19, outer=(.2, .8))
        self.assertEqual(len(report["times_s"]), 20)
        self.assertIn(.1, report["times_s"])
        self.assertTrue(np.all(np.diff(report["times_s"]) > 0))
        for tau in (.008, .0097, .012):
            rows = solve(emit(report, tau))["grid_probes"]
            def error(k):
                return np.array([r["interpolation_error_K"] for r in
                                 rows[k]["grid_modal"]["sampling_audit"]["windows"]])
            for w in (.2, .5, .8):
                actual = 2*(1-w)*error("strip")+(2*w-1)*error("half")
                self.assertTrue(np.all(abs(actual)*1e6 <= report["planned_upper_uK"]))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            plan(intervals=1)
        with self.assertRaises(ValueError):
            plan(lag=(.01, .009))
        with self.assertRaises(ValueError):
            emit(plan(12, 7, 4, intervals=5), .02)
