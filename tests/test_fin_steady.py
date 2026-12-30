import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.fin_steady import diagnostic, profile_fit, recurrence_floor
from benchmarks.fin_holdout import D, L, X


class SteadyTests(unittest.TestCase):
    def test_exact_offset_fin(self):
        for ratio in (1., 10., 18.):
            m = np.sqrt(4*ratio/D)
            y = 21*np.cosh(m*(L-X))/np.cosh(m*L)-1.2
            self.assertLess(recurrence_floor(y), 1e-13)
            self.assertLess(profile_fit(y, h_over_k=ratio)['max_error_K'], 1e-12)
            y[1] += .8
            self.assertGreater(recurrence_floor(y), .1)
            self.assertLessEqual(recurrence_floor(y), profile_fit(y, h_over_k=ratio)['max_error_K'])

    def test_free_datum_against_lp(self):
        y = np.array([27., 12.6, 4.7, 2., .8, .23])
        m = np.sqrt(4*10/D)
        for s in (0., .00025, .0005, .001):
            lo = np.cosh(m*(L-X-s))/np.cosh(m*L)
            hi = np.cosh(m*(L-np.maximum(0, X-s)))/np.cosh(m*L)
            one = np.ones_like(y)
            lp = linprog([0, 0, 1], np.vstack((np.c_[lo, one, -one],
                                               np.c_[-hi, -one, -one])),
                         np.r_[y, -y], bounds=[(0, None), (None, None), (0, None)])
            self.assertTrue(lp.success)
            self.assertAlmostEqual(profile_fit(y, s, 10)['max_error_K'], lp.fun, places=10)

    def test_drift_and_domain(self):
        data = np.arange(42.).reshape(6, 7)
        self.assertEqual(diagnostic(data, 4)['drop_change_K'], [0.]*5)
        with self.assertRaises(ValueError):
            diagnostic(data, 3)
        with self.assertRaises(ValueError):
            profile_fit(data[0, 1:], .0035)
        with self.assertRaises(ValueError):
            recurrence_floor([1, 2, 3])
