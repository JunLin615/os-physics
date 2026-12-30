import unittest
import numpy as np

from benchmarks.fin_causal import integrals
from benchmarks.fin_memory import C, RHO, M, cover
from benchmarks.fin_reference import seconds, study


class ReferenceTests(unittest.TestCase):
    def test_shifted_ramp(self):
        d, alpha = .008, 15/(RHO*C)
        decay = alpha*M*M
        support = [dict(run=i+1, time_s=t, price="-1", sign=1-2*i)
                   for i, t in enumerate((700., 710.))]
        cost = seconds(support, d, alpha, decay, decay, 0., .23, shared=True)
        for shift in (-.23, .23):
            t = np.array([700.+shift, 710.-shift])
            mass, moment = integrals(t, d, alpha)
            residual = t*(1-mass)+moment
            self.assertLess(abs(np.diff(residual)[0]), float(cost))
        self.assertLess(cost, seconds(support, d, alpha, decay, decay, 0., .23))

    def test_reprice(self):
        t = np.arange(201.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        data = cover(runs, cells=2, kernel_skew=True, averaged_slew=True, far_outliers=1)
        self.assertEqual(study(data, 0.)["lower_K"], data["min_robust_K"])
        values = [study(data, .001, q)["lower_K"] for q in (0., .001, None)]
        self.assertEqual(values, sorted(values, reverse=True))
        self.assertGreater(values[0], values[-1])
        with self.assertRaises(ValueError):
            study(data, .001, -1.)
        data["rows"][0]["additional_checks"] = []
        self.assertEqual(study(data, .001)["lower_K"], 0.)
