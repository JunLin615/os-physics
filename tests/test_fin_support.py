import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.fin_holdout import D, L, X
from benchmarks.fin_support import combine


class CommonSamples(unittest.TestCase):
    def test_direct_sample_lp(self):
        # Fast rod, fixed calibration, force opposite corrections to
        # two moments of the same two unknown sample errors per channel.
        m = np.sqrt(4*(39.1085/3.74382)/D)
        r = np.cosh(m*(L-X[2]))/np.cosh(m*(L-X[1]))
        w = np.array([[.5, .5], [.6, .4]])
        records = np.array([[.02, 3., 3*r+.05, 0., 1.], [.05, 3., 3*r-.05, 0., 1.]])
        out = combine(records, w, np.inf, gain_radius=0., offset_K=0.)
        primal = linprog([0., 0., 0., 0., 1.],
                         np.c_[np.vstack([np.eye(4), -np.eye(4)]), -np.ones(8)], np.zeros(8),
                         np.c_[r*w, -w, np.zeros(2)], [.05, -.05],
                         bounds=[(None, None)]*4+[(0., None)])
        self.assertTrue(primal.success)
        self.assertAlmostEqual(out["sample_floor_K"], primal.fun, places=10)
        self.assertGreater(primal.fun, .3)
        self.assertTrue(all(m >= 0 for m in out["multipliers"]))

    def test_no_conflict_and_validation(self):
        data = np.array([[.05, 0., 0., 0., 1.]])
        self.assertIsNone(combine(data, np.ones((1, 1)), 15.)["multipliers"])
        with self.assertRaises(ValueError):
            combine(data, np.array([[1.1, -.1]]), 15.)
