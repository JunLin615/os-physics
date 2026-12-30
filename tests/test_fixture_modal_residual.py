import unittest

import numpy as np
from scipy.sparse import csc_matrix

from benchmarks.fixture_modal_residual import estimate


class Residual(unittest.TestCase):
    def test_nonproportional(self):
        rng = np.random.default_rng(47)
        m = np.diag([1., 2., 1.])
        k = np.diag([2., 4., 8.])
        tangent = k+np.ones((3, 3))
        field = dict(mass_free=csc_matrix(m), tangent_free=csc_matrix(tangent),
                     bulk_free=csc_matrix(k), free=np.arange(3), vectors=rng.normal(size=(3, 3)))
        loads = rng.normal(size=(3, 2))
        for hz in (.1, .25, .5):
            w = 2*np.pi*hz
            a = tangent-w*w*m+1j*w*(.1*m+.03*k)
            exact = loads.T@np.linalg.solve(a, loads[:, 0])
            for count in (1, 2, 3):
                row = estimate(field, loads, count, hz, .1, .03)
                error = abs(exact-(np.array(row["real_m_N"])+1j*np.array(row["imag_m_N"])))
                self.assertTrue(np.all(error <= np.array(row["radius_m_N"])+1.e-12))
                if count == 3:
                    self.assertLess(max(row["radius_m_N"]), 1.e-12)
            enriched = estimate(field, loads, 1, hz, .1, .03, enrich=2)
            self.assertEqual(enriched["dimension"], 3)
            self.assertLess(max(enriched["radius_m_N"]), 1.e-12)
            np.testing.assert_allclose(exact, np.array(enriched["real_m_N"])+1j*np.array(enriched["imag_m_N"]))
        with self.assertRaises(ValueError):
            estimate(field, loads, 1, 1., 1., 1., enrich=-1)
        with self.assertRaises(ValueError):
            estimate(field, loads, 1, 1., 0., 1.)

    def test_tight_single_mode_limit(self):
        # Excluded pole with inertial forcing, zero dynamic real part.
        field = dict(mass_free=csc_matrix(np.eye(2)), tangent_free=csc_matrix(np.diag([2., 1.])),
                     bulk_free=csc_matrix(np.eye(2)), free=np.arange(2), vectors=np.eye(2))
        row = estimate(field, np.array([[0.], [1.]]), 1, 1/(2*np.pi), 1e-6, 0.)
        self.assertAlmostEqual(row["radius_m_N"][0]/1e6, 1., places=11)
