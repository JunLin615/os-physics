import unittest

import numpy as np

from benchmarks.fin_holdout import C, D, L, RHO, X
from benchmarks.fin_rates import RATES, constraints_for, floor
from benchmarks.fin_spacing import cover


class SpacingTests(unittest.TestCase):
    def setUp(self):
        self.rows = np.column_stack([RATES, np.zeros((len(RATES), 3)), np.ones_like(RATES)])

    def test_ratio_extrema(self):
        q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*RATES/15.)
        for a, b in ((-2, -1), (-1, 1), (1, 2)):
            _, _, low, high = constraints_for(self.rows, 15., 1., .05, .5, (a, b))
            samples = []
            for i in range(-4, 5):
                for j in range(-4, 5):
                    if 4*a <= j-i <= 4*b:
                        n, f = X[1]+i*.00025, X[2]+j*.00025
                        samples.append(np.cosh(q*(L-f))/np.cosh(q*(L-n)))
            np.testing.assert_allclose(low, np.min(samples, axis=0), rtol=1e-13)
            np.testing.assert_allclose(high, np.max(samples, axis=0), rtol=1e-13)

    def test_initial_disagreement(self):
        pairs = [[0., -.2], [0., .2]]
        self.assertEqual(floor(self.rows, 15.)["relaxed_floor_K"], 0.)
        out = cover(self.rows, 15., cells=4, initial=pairs)
        self.assertAlmostEqual(out["best"]["relaxed_floor_K"], .2)
        with self.assertRaises(ValueError):
            cover(self.rows, 15., cells=0)
        with self.assertRaises(ValueError):
            floor(self.rows, 15., spacing_change_mm=(-1., 1.))
