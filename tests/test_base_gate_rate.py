import unittest

import numpy as np

from benchmarks.base_gate_rate import follow_rate, perturbation
from benchmarks.base_rates import bound


class Duration(unittest.TestCase):
    def test_quadratic_chord(self):
        row = perturbation(np.array([0., 1.]), lambda t: t**3/3, [.2, .8], .3, .1, 1e-15)
        # Mean of t² over a gate of width w is center²+w²/12.
        self.assertGreater(row["allowance_rad"], (.33**2-.3**2)/12)
        self.assertAlmostEqual(row["curvature_span_rad_s"], 2.)

    def test_step_in_derivative(self):
        # A unit jump in the chord just outside the nominal right end.
        def primitive(t):
            return np.maximum(t-.601, 0.)
        row = perturbation(np.array([0., .601, 1.]), primitive, [.5, .5], .2, .1, 1e-15)
        self.assertAlmostEqual(row["slope_jump_rad"], 1.)
        self.assertGreater(row["allowance_rad"], .009/.22)
        for guard in (-1., np.nan):
            with self.assertRaises(ValueError):
                perturbation(np.array([0., 1.]), primitive, [.4, .6], .2, .1, guard)

    def test_center_clock(self):
        knots = np.array([0., .03])
        widths = np.array([.00025, .002])
        report = bound(knots, lambda t: -t, second=lambda t: t**2+widths[1]**2/12)
        histories = [(knots, lambda t: -.5*t**2), (knots, lambda t: t**3/3)]
        result = follow_rate(report, histories, widths, 1.e-20)
        for key in ("maximum", "minimum"):
            row = result[key]
            a, b = report[key]["samples_s"]
            self.assertAlmostEqual(row["witness_rad"], -a-b*b-row["widths_s"][1]**2/12)
            lo, hi = row["range_rad"]
            self.assertLessEqual(lo, row["witness_rad"])
            self.assertGreaterEqual(hi, row["witness_rad"])
        with self.assertRaises(ValueError):
            follow_rate(report, histories, widths*5, 1.e-20)
