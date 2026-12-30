"""Even nodal sensors at very small spacings and element boundaries."""
import unittest

import numpy as np

from os_physics._bow_patch_rows import top


class PatchRows(unittest.TestCase):
    def test_curvature(self):
        for n, p in ((1, 4), (2, 3), (3, 2), (5, 4)):
            x = np.linspace(-.5, .5, n*p+1)[:n*p//2+1]
            for d in (1e-11, 1e-8, .1, .4):
                row = top(n, p, 1., [d, .2, .3]).reshape(len(x), len(x), -1)
                self.assertFalse(row[:, :, :-1].any())
                values = row[:, :, -1].sum(axis=1)
                self.assertAlmostEqual(values.sum()/d, 0., delta=1e-12)
                self.assertAlmostEqual(values @ x**2/d, -2., delta=1e-12)
                if p == 4:
                    self.assertAlmostEqual(values @ x**4/d, -2*d*d-.2**2, delta=1e-12)

    def test_corner(self):
        # u=|x|, d < width/2. The displaced mean increases by d²/width.
        for n in (2, 4):
            x = np.linspace(-.5, 0., n//2+1)
            d = 1e-11
            row = top(n, 1, 1., [d, .5, 1.]).reshape(len(x), len(x), -1)
            self.assertAlmostEqual(row[:, :, -1].sum(axis=1) @ abs(x)/d, -4.)

    def test_outside(self):
        with self.assertRaises(ValueError):
            top(1, 3, 1., [.4000000000000001, .2, .25])
