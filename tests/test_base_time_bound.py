import unittest

import numpy as np

from benchmarks.base_gauges import request
from benchmarks.base_sync import filtered_modes
from benchmarks.base_time_bound import discrepancy, study


class UniformTimeBound(unittest.TestCase):
    def test_invisible_eighth_degree(self):
        # T8 vanishes at every comparison node and reaches 1 at the ends.
        def reference(t):
            return np.cos(8*np.arccos(1-2*t)), [2**15*40320.]
        row = discrepancy([0., 1.], np.zeros_like, reference, 0.)
        self.assertLess(row["max_sample_rad"], 1e-13)
        self.assertAlmostEqual(row["max_remainder_rad"], 1.)
        self.assertGreaterEqual(row["bound_rad"], 1.)

    def test_polynomial(self):
        # Interior maximum of a quadratic between comparison nodes.
        row = discrepancy([0., 1.], lambda t: 4*t*(1-t),
                          lambda t: (np.zeros_like(t), [0.]), 1.e-13)
        self.assertLess(row["max_sample_rad"], 1.)
        self.assertGreaterEqual(row["bound_rad"], 1.)
        self.assertAlmostEqual(row["bound_rad"], 1.)

    def test_derivative_after_reversal(self):
        w = np.sqrt(4000.)
        weights = np.zeros(12)
        weights[9] = 1.
        _, limits = filtered_modes(request()["structure"], [0., .02, .05],
                                   [[0., 0., 0.], [1., 0., 0.], [-.5, 0., 0.]],
                                   [], 2*w, weights, 1/w, return_eighth=True)

        def eighth(t):
            # Differentiate the filtered triple-pole unit ramp eight times.
            z = w*t
            return -2.5*w**5*(15-6*z+.5*z*z)*np.exp(-z)

        left = np.linspace(0., .02, 101)
        right = np.linspace(.02, .05, 101)
        self.assertLessEqual(max(abs(50*eighth(left))), limits[0]*(1+1e-12))
        self.assertLessEqual(max(abs(50*eighth(right)-100*eighth(right-.02))),
                             limits[1]*(1+1.e-12))

    def test_support(self):
        report = study(1)
        self.assertLess(report["time_bound_rad"], 2.1e-14)
        for key in ("minimum", "maximum"):
            row = report[key]
            np.testing.assert_allclose(np.subtract(row["time_adjusted_rad"], row["range_rad"]),
                                       [-report["time_bound_rad"], report["time_bound_rad"]],
                                       atol=1e-20, rtol=0.)
