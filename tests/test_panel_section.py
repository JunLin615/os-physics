from itertools import product
from math import factorial, prod
import unittest

import numpy as np

from benchmarks.panel_section import rule, weights
from benchmarks.panel_depth import mechanical


class Section(unittest.TestCase):
    def test_degree_five(self):
        b, w = rule()
        for p in product(range(6), repeat=4):
            if sum(p) <= 5:
                exact = 6*prod(map(factorial, p))/factorial(3+sum(p))
                self.assertAlmostEqual(w @ np.prod(b**p, axis=1), exact, places=14)

    def test_linear_reproduction(self):
        n = 4
        vertex, full = weights(n, 2)
        np.testing.assert_allclose(vertex, mechanical(n, 2), rtol=0., atol=1e-19)
        a = 1-np.linspace(1., 0., n+1)**2
        x = np.empty(2*n+1)
        x[::2], x[1::2] = a, (a[1:]+a[:-1])/2
        y = np.linspace(0., 1., 2*n+1)
        # y² and y differ only by a mirror-even term.
        for field in (x[:, None]+2*y, np.tile(y**2, (len(x), 1))):
            sampled = (vertex*field[::2, ::2]).sum()
            integrated = (full*field).sum()
            self.assertAlmostEqual(sampled, integrated, delta=1e-18)
        # Asymmetric cubic samples give a nonzero projection difference.
        self.assertGreater(abs((full*y**3).sum()-(vertex*y[::2]**3).sum()), 1e-10)
