import unittest

import numpy as np

from benchmarks.fixture_curves import patch
from benchmarks.fixture_hex import Fixture


class CurvedStop(unittest.TestCase):
    def test_interior_strip(self):
        x, y = np.meshgrid([-1., 0., 1.], [-1., 0., 1.], indexing="ij")
        for u in (x, y):
            d = .02**2-(u-.3)**2
            self.assertLess(d.max(), 0.)
            B, w = patch(d, 6)
            self.assertAlmostEqual(w.sum(), .08, places=12)
            self.assertAlmostEqual(w @ (B @ d.ravel()), 8*.02**3/3, places=12)

    def test_parabola(self):
        x, y = np.meshgrid([-1., 0., 1.], [-1., 0., 1.], indexing="ij")
        d = y-x*x
        B, w = patch(d, 8)
        self.assertAlmostEqual(w.sum(), 4/3)
        self.assertAlmostEqual(w @ (B @ d.ravel()), 8/15)

    def test_feedback(self):
        f = Fixture()
        a = f.solve(curve_order=12)
        self.assertLess(abs(a["balance_W"]), 1e-10)
        self.assertLess(abs(a["net_N"]), 1e-9)
        self.assertGreater(a["compression_N"], 0.)
        b = f.solve(gap_nm=1000., curve_order=6)
        self.assertEqual(b["compression_N"], 0.)
        self.assertAlmostEqual(b["shoe_W"], f.solve(gap_nm=1000.)["shoe_W"])
