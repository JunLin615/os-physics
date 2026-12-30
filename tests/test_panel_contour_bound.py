import unittest
from unittest.mock import patch

import mpmath as mp

from benchmarks.panel_contour_bound import parabolic_budget
from benchmarks.panel_contour_check import study
from test_panel_joint_readout import case


class ContourBound(unittest.TestCase):
    def test_exact_exponential_and_repeated_lag(self):
        with mp.workdps(65):
            for count in (16, 24, 32):
                bounds = parabolic_budget(1, count)
                h = mp.mpf(8)/count
                for time in (mp.mpf(".0001"), mp.mpf(1), mp.mpf(50)):
                    for power in (1, 2):
                        # unit static gain, unit relaxation and optional identical filter
                        exact = 1-mp.exp(-time)*(1+(power-1)*time)
                        total = 0
                        for j in range(-count, count+1):
                            z = 2+1j*h*j
                            s = z*z/time
                            weight = .5 if abs(j) == count else 1
                            total += weight*mp.re(mp.exp(z*z)*z/(s*(1+s)**power))
                        self.assertLess(abs(total*h/(mp.pi*time)-exact), bounds["total_K"][1])
        for args in ((1, 0), (-1, 24), (float("inf"), 24)):
            with self.assertRaises(ValueError):
                parabolic_budget(*args)

    @patch("benchmarks.panel_contour_check.pulse_audit")
    @patch("benchmarks.panel_contour_check.audit")
    @patch("benchmarks.panel_contour_check.joint")
    def test_retain_observed_and_assumed_errors(self, solve, audit, pulse):
        cal, records = case()
        audit.return_value = dict(discrepancy_K=[1e-10]*2)
        pulse.return_value = dict(discrepancy_K=[2e-10]*2)
        solve.return_value = dict(selected=[{}, {}])
        r = study(cal, records, [0.], pulse=True, quadrature=True)
        old, new = r["fits"][-2:]
        self.assertGreater(new["calibration_step_K"], old["calibration_step_K"])
        self.assertGreater(new["pulse_step_K"], old["pulse_step_K"])
        self.assertGreater(old["pulse_step_K"], 1e-6)
        self.assertTrue(new["with_quadrature"])
