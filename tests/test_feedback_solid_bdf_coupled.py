import unittest

import numpy as np
from scipy.linalg import cho_factor

from benchmarks.feedback_solid_bdf import advance as extrapolate
from benchmarks.feedback_solid_bdf_coupled import advance, close


class CoupledBDF(unittest.TestCase):
    def test_stiff_scalar_feedback(self):
        initial = np.array([1.])
        args = (initial, np.eye(1), np.eye(1), lambda u: -39*u, 1., 10)
        predicted, _ = extrapolate(*args)
        corrected, report = advance(*args)
        self.assertGreater(abs(predicted[0]), 1.)
        self.assertLess(abs(corrected[0]), .001)
        self.assertLess(report["max_step_defect_J"], 1e-11)
        self.assertLessEqual(max(r["calls"] for r in report["feedback"]), 4)

    def test_unresolved(self):
        with self.assertRaisesRegex(RuntimeError, "step 5"):
            close(np.zeros(1), cho_factor(np.eye(1)), np.ones(1), .1,
                  lambda u: np.exp(-u), 1., 5, limit=1)

    def test_independent_balance_check(self):
        C = np.array([[2., 1.], [1., 2.]])
        initial = np.array([.2, .1])
        times = [initial]
        heat = lambda u: u**2
        final, report = advance(initial, C, C, heat, .1, 4, scales=(1., 2.),
                                observe=lambda i, x: times.append(x))
        for i in range(2, 5):
            x = times[i]
            rate = (3*x-4*times[i-1]+times[i-2])/.05
            residual = C @ (rate+x)-(1+i/4)*heat(x)
            self.assertLess(abs(residual).max(), 1e-10)
        self.assertLess(report["max_nodal_defect_J"], 1e-11)
        np.testing.assert_array_equal(times[-1], final)
