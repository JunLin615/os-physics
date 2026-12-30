import unittest

import numpy as np

from benchmarks.fixture_mass_front import active, band
from benchmarks.fixture_pressure import tangent
from benchmarks.fixture_transfer import SIZE


AREA = SIZE[0]*SIZE[1]/10


class ShoeBand(unittest.TestCase):
    def test_linear_profile(self):
        grid = np.tile(np.linspace(-1., 1., 5), (3, 1))
        np.testing.assert_allclose(active(grid, 0), .5*AREA)
        out = band(grid*1.e-9, .25e-9, 0, 10)
        np.testing.assert_allclose(out["switchable_m2"], .25*AREA)
        # Integral of a tent with unitless base fraction .25 and height .25 nm.
        exact = .5*.25*.25*1.e3*AREA
        np.testing.assert_allclose(out["envelope_N"], [.9*exact, 1.1*exact])

    def test_curved_profile_and_force(self):
        x = np.tile(np.linspace(-1., 1., 5), (3, 1))
        grid = (x*x-.25)*1.e-9
        lo, hi = active(grid, 5)
        self.assertLessEqual(lo, .5*AREA)
        self.assertGreaterEqual(hi, .5*AREA)
        out = band(grid, .1e-9, 6, 16)
        actual = (np.sqrt(.35)-np.sqrt(.15))*AREA
        self.assertLess(out["switchable_m2"][0], actual)
        self.assertGreater(out["switchable_m2"][1], actual)
        f, k = tangent(grid)
        for change in (x*1.e-10, np.full_like(x, -1.e-10)):
            r = tangent(grid+change)[0]-f-k @ change.ravel()
            self.assertGreater(r.sum(), 0.)
            self.assertLess(r.sum(), out["envelope_N"][1])

    def test_ties(self):
        grid = np.ones((3, 5))
        for c, fraction in ((-1., 0.), (0., 1.), (1., 1.), (2., 0.)):
            np.testing.assert_allclose(band(c*grid, 1., 0)["switchable_m2"], fraction*AREA)
        for args in ((grid, 0., 0), (grid, 1., -1), (grid, 1., 0, 0), (grid.T, 1., 2)):
            with self.assertRaises(ValueError):
                band(*args)
