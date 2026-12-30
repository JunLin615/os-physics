import unittest

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

from benchmarks.fixture_sensors import direct, response


class Direct(unittest.TestCase):
    def test_consistent_mass(self):
        M = np.array([[2., .25], [.25, 1.]])
        K = np.array([[10., -1.], [-1., 5.]])
        B = np.array([[8., -1.], [-1., 4.]])
        w2, phi = eigh(K, M)
        field = dict(free=np.array([0, 2]), vectors=np.zeros((3, 2)), mass_free=csr_matrix(M),
                     tangent_free=csr_matrix(K), bulk_free=csr_matrix(B))
        args = [.2, .5], .1, .02
        a = direct(field, [2, 0], *args)
        b = response(np.sqrt(w2), phi.T @ B @ phi, phi[::-1], *args)
        for key in b:
            np.testing.assert_allclose(a[key], b[key], atol=1.e-14)
        self.assertLess(max(a["residual_N"]), 1.e-14)
        with self.assertRaises(ValueError):
            direct(field, [1], *args)

    def test_singular(self):
        field = dict(free=np.array([True]), vectors=np.ones((1, 1)), mass_free=csr_matrix([[1.]]),
                     tangent_free=csr_matrix([[1.]]), bulk_free=csr_matrix([[1.]]))
        self.assertIn("unresolved", direct(field, [0], [1/(2*np.pi)], 0., 0.))

    def test_quadratic_area_average(self):
        from benchmarks.fixture_sensors import footprints
        from benchmarks.fixture_transfer import SIZE
        from test_fixture_mac import fields
        for reverse in (False, True):
            field = fields((2, 2, 1), reverse)
            weights = footprints(field, [[SIZE[0]/2, SIZE[0], 0., SIZE[1]/2]])
            values = field["vectors"].reshape(-1, 3)
            # x in [1/2,1], y in [0,1/2], z=1 in normalized coordinates.
            expected = [1+3/16, 1/4+7/12, 3/4+1/12]
            np.testing.assert_allclose(weights[0] @ values, expected)
            with self.assertRaises(ValueError):
                footprints(field, [[SIZE[0]/3, SIZE[0], 0., SIZE[1]/2]])
