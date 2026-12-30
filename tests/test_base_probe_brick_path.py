"""Fixed footprints on a clamped Q2 beam, independent of optional assembly."""
import unittest

import numpy as np

from benchmarks.base_probe_brick_path import tip, weights


class BrickPath(unittest.TestCase):
    def test_quadratic_moments(self):
        for n in (1, 2, 3):
            nodes = np.linspace(0., 100., 2*n+1)
            for x, width in [(0, 0), (100, 0), (77, 0), (54, 4), (50, 12), (50, 100)]:
                row = weights(n, x, width)
                self.assertAlmostEqual(row.sum(), 1.)
                self.assertAlmostEqual(row @ nodes, x)
                self.assertAlmostEqual(row @ nodes**2, x*x+width**2/12)

    def test_component_order_and_length(self):
        for n in (1, 2):
            x = np.linspace(0., .2, 4*n+1)[1:]
            y = np.linspace(0., .1, 2*n+1)
            X, Y, Z = np.meshgrid(x, y, y, indexing="ij")
            field = np.stack([X, X*Y**2, X*Z]).ravel()
            row = tip(n, [0., .8, .6], (77, 58), 4)
            expected = .2*(.8*(.077**2+.004**2/12)+.6*.058)
            self.assertAlmostEqual(row @ field, expected, places=16)

    def test_coverage(self):
        for width in (-1, np.nan, 1e-20, 47):
            with self.assertRaises(ValueError):
                weights(2, 77, width)
