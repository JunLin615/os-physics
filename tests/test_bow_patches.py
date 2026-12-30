"""Physical square-pair calibration on a reflection-symmetric plate."""
import unittest

import numpy as np

from benchmarks.bow_patches import mean, sensor


class Patch(unittest.TestCase):
    def test_area_moments(self):
        for n, p in [(1, 4), (2, 2), (3, 2), (2, 3), (3, 3)]:
            x = np.linspace(-.5, .5, n*p+1)[:n*p//2+1]
            for c, w in [(.25, .1), (0, 1), (.15, .25), (-.4, .1)]:
                row = mean(n, p, 1., c, w)
                self.assertAlmostEqual(row.sum(), 1.)
                self.assertAlmostEqual(row @ x**2, c*c+w**2/12)
                if p == 4:
                    self.assertAlmostEqual(row @ x**4, c**4+c*c*w*w/2+w**4/80)

    def test_calibration(self):
        for n, p in [(1, 4), (2, 2), (3, 2), (2, 3), (3, 3)]:
            L = .001
            x = np.linspace(-L/2, L/2, n*p+1)[:n*p//2+1]
            for d in (.00025, .0004):
                row = sensor(n, p, L, d, .0001)
                z = np.linspace(0., 1., n*p+1)
                X, Y, Z = np.meshgrid(x, x, z, indexing="ij")
                field = (3e-7+1.7*X**2+4*Y**2)*Z
                self.assertAlmostEqual(row @ field.ravel(), -1.7*L, places=15)

    def test_footprint(self):
        for d, w in [(0., .1), (.25, 0.), (.4, .21), (.1, np.nan)]:
            with self.assertRaises(ValueError):
                sensor(2, 2, 1., d, w)
