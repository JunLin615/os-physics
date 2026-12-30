import unittest

import numpy as np

from benchmarks.fixture_mass_cut import audit, enclosure
from benchmarks.fixture_mass_front import active
from benchmarks.fixture_pressure import tangent
from benchmarks.fixture_transfer import SIZE


class ContactMatrix(unittest.TestCase):
    def test_affine_exact_products(self):
        x = np.tile(np.linspace(0., 1., 5), (3, 1))
        y = np.tile(np.linspace(0., 1., 3)[:, None], (1, 5))
        scale = 1.e12*SIZE[0]*SIZE[1]/10
        for limit in (0., .125, .5, .75, 1.):
            low, high, missed = enclosure(x-limit, 0)
            self.assertEqual(missed, 0.)
            np.testing.assert_array_equal(low, high)
            for i, j in ((0, 0), (1, 0), (0, 2), (1, 1), (2, 0)):
                row = (x**i*y**j).ravel()
                exact = (1.-limit**(2*i+1))/((2*i+1)*(2*j+1))
                self.assertAlmostEqual(row @ low @ row/scale, exact, places=13)

    def test_curved_matrix_order(self):
        x = np.tile(np.linspace(-1., 1., 5), (3, 1))
        grid = (x*x-.23)*1.e-9
        # Compare with independent polynomial cut integration.
        f, jac = tangent(grid, 24)
        low, high, missed = enclosure(grid, 5)
        np.testing.assert_allclose([low.sum(), high.sum()], active(grid, 5)*1.e12)
        self.assertGreater(np.linalg.eigvalsh(jac.toarray()-low)[0], -1.e-7)
        self.assertGreater(np.linalg.eigvalsh(high-jac.toarray())[0], -1.e-7)
        self.assertLess(abs(f.sum()-low.sum(axis=0) @ grid.ravel()), missed)
        with self.assertRaises(ValueError):
            enclosure(grid, -1)
        with self.assertRaises(ValueError):
            enclosure(grid.T, 0)

    def test_known_assembly_error(self):
        grid = np.full((3, 5), 1.e-9)
        jac = enclosure(grid, 0)[0]+np.eye(15)*3.
        row = audit(grid, jac, np.eye(15)*4., 5., 0)
        np.testing.assert_allclose(row["eigen_interval_per_s2"], -12.)
        self.assertAlmostEqual(row["norm_min_per_s2"], 12.)
        for key in ("force_min_sqrtkg_m_s2", "force_error_sqrtkg_m_s2"):
            self.assertAlmostEqual(row[key], 6.e-9*np.sqrt(15), places=16)
