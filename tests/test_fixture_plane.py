import unittest

import numpy as np

from benchmarks.fixture_cuts import _interior_delta, basis, study
from benchmarks.fixture_flux import _tetra, _brick, L, D


class FixturePlane(unittest.TestCase):
    def test_interior_kink(self):
        coarse, fine = (1,1,1), (2,2,1)
        x = _tetra(coarse,3)[0]
        y = _tetra(fine,3)[0]
        # min(x/L,z/D) is P1 on the coarse tetrahedra. Refining x and y
        # only moves the diagonal cuts through the kink.
        u = np.minimum(x[:,0]/L, x[:,2]/D)
        v = basis(y, coarse, "P1") @ u
        np.testing.assert_allclose(basis(x, fine, "P1") @ v, u)
        self.assertGreater(_interior_delta(coarse, fine, "P1", u, v), .1)

    def test_quadratic(self):
        coarse, fine = (1,1,2), (2,2,1)
        x = _brick(coarse,3)[0]
        y = _brick(fine,3)[0]
        u = (x[:,0]/L*x[:,2]/D)**2
        v = basis(y, coarse, "Q2") @ u
        self.assertLess(_interior_delta(coarse, fine, "Q2", u, v), 1e-13)

    def test_count(self):
        with self.assertRaises(ValueError):
            list(study(mechanical_plane=0))
