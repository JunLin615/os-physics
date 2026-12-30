import unittest

import numpy as np

from benchmarks.panel_partition import compare, quadratic
from benchmarks.panel_patch import covered_flux


class Deposition(unittest.TestCase):
    def test_cut_flux_moments(self):
        u, w = np.polynomial.legendre.leggauss(32)
        y, z = .75+.2*u, .4+.3*u
        basis = lambda x: np.cos(np.pi*np.outer(x, np.arange(12)))*np.r_[1., np.full(11, np.sqrt(2.))]
        q = np.outer((.4*w*(y-.5)) @ basis(y), (.3*w) @ basis(z))
        np.testing.assert_allclose(q, covered_flux(12, 12, (.1, .7)), atol=1e-14)

    def test_signed_power(self):
        for direct, loss in ((.1, 0.), (0., .1), (.2, .1)):
            row = compare(48, 1, (0., 1.), direct, loss)
            ref = quadratic(6, 10, direct, loss)
            self.assertAlmostEqual(row["positive_solid_W"]+row["direct_bead_W"]-
                                   row["extraction_W"], ref["net_W"])
            self.assertAlmostEqual(ref["net_W"], -.2*loss)
            for key in ("switch_K", "final_K"):
                self.assertAlmostEqual(row[key], ref[key], delta=.001)
        with self.assertRaises(ValueError):
            compare(12, 4, (0., .5), .6, .5)

    def test_endpoint_flip_at_fixed_power(self):
        before, after = [compare(32, 8, (0., .5), d, 0.) for d in (0., .1)]
        self.assertLess(before["switch_K"], .45)
        self.assertGreater(after["switch_K"], .45)
        self.assertAlmostEqual(after["direct_bead_W"], .01)
        self.assertAlmostEqual(after["positive_solid_W"]+after["direct_bead_W"], .25)
