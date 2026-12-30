import unittest
from unittest.mock import patch

from benchmarks.panel_common_calibration import rebuild
from benchmarks.panel_contour_check import alternate, audit, study


class ContourCheck(unittest.TestCase):
    def test_cold_and_delayed_steps(self):
        for extra in ({}, dict(q2=[2, 4, 4], cells=8)):
            fit = dict(ny=4, nz=4, depth_contrast=.51, wire_J_K=.002, lag_s=.003, **extra)
            reference = rebuild(fit)
            values = alternate(fit, 0., 0.)
            self.assertEqual(values.keys(), reference.keys())
            for k in values:
                self.assertLess(abs(values[k]-reference[k][0]), 1.e-8)

    @patch("benchmarks.panel_contour_check.alternate")
    def test_indexed_worst_and_failure(self, solve):
        records = [dict(fits=[{}, {}])]*2
        t = dict(short=[.5]*3)
        cal = dict(tables_K=[[t, t], [t, dict(short=[.5, .5, .75])]])
        solve.return_value = dict(short=.5)
        r = audit(cal, records)
        self.assertEqual(r["discrepancy_K"], [.25, .25])
        self.assertEqual(r["peak"]["channel"], "rejected")
        self.assertEqual(r["peak"]["hypothesis"], 1)
        solve.side_effect = ArithmeticError("failed inversion")
        failed = study(cal, records, [0.])
        self.assertIn("unresolved", failed)
        self.assertNotIn("fits", failed)
        self.assertNotIn("discrepancy_K", failed)
