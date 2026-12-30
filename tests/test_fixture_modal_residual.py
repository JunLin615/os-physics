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

    def test_signed_discrepancy(self):
        from benchmarks.fixture_modal_residual import discrepancy
        # Deliberately imperfect trial and reference, nonsymmetric K.
        k = np.array([[4., 1.], [2., 3.]])
        field = dict(tangent_free=csc_matrix(k), bulk_free=csc_matrix(k),
                     mass_free=csc_matrix(np.eye(2)))
        q = np.array([[.7j, .5], [.1, 2.j]])
        ref = np.array([1., -.5j])
        loads = np.eye(2)
        out = discrepancy(field, loads, q, ref, 2., .25, .5)
        self.assertLess(max(out["closure"]["magnitude"]), 1.e-13)
        np.testing.assert_allclose(out["difference"]["magnitude"], abs(ref-q[:, 0]))
        a = k-4*np.eye(2)+1j*(.5*np.eye(2)+k)
        expected = -q.T@(loads[:, 0]-a@ref)
        np.testing.assert_allclose(out["direct"]["real"], expected.real)
        np.testing.assert_allclose(out["direct"]["imag"], expected.imag)

    def test_mixed_correction(self):
        from benchmarks.fixture_modal_residual import refine
        k = np.array([[4., 1.], [1., 3.]])
        field = dict(tangent_free=csc_matrix(k), bulk_free=csc_matrix(k),
                     mass_free=csc_matrix(np.eye(2)), vectors=np.eye(2), free=np.arange(2))
        ref = np.array([1., -.5j])
        loads = np.eye(2)
        w = 2.
        u, history = refine(field, loads, ref, w, .25, .5, 2)
        np.testing.assert_array_equal(ref, [1., -.5j])
        a = k-4*np.eye(2)+1j*(.5*np.eye(2)+k)
        expected = np.linalg.solve(a, loads[:, 0])
        np.testing.assert_allclose(u, expected)
        self.assertLess(history[1]["residual_N"], 1.e-12)
        np.testing.assert_allclose(history[2]["change_m_N"], abs(expected-ref))
        self.assertEqual(history[0]["change_m_N"], [0., 0.])
        row = estimate(field, loads, 2, w/(2*np.pi), .25, .5, reference=ref, refined=u)
        self.assertLess(max(row["refined_balance_m_N"]["difference"]["magnitude"]), 1.e-12)
        self.assertGreater(max(row["balance_m_N"]["difference"]["magnitude"]), .1)

    def test_reapply_signed_correction(self):
        from scipy.sparse.linalg import splu
        from benchmarks.fixture_modal_residual import reapplied
        # Deliberately inexact primal and receiver approximations.
        mass = np.diag([1., 2.])
        bulk = np.diag([4., 3.])
        tangent = bulk+np.ones((2, 2))
        field = dict(tangent_free=csc_matrix(tangent), bulk_free=csc_matrix(bulk),
                     mass_free=csc_matrix(mass))
        loads = np.array([[1., .25], [0., .75]])
        w, alpha, beta = 2., .25, .125
        a = tangent-w*w*mass+1j*w*(alpha*mass+beta*bulk)
        metric = splu(csc_matrix(tangent+(w*w*beta/alpha)*bulk))
        exact = np.linalg.solve(a, loads)
        q = exact+np.array([[.01j, .02], [.02, .01j]])
        row = reapplied(field, loads, q, w, alpha, beta, metric)
        correction = np.array(row["real_m_N"])+1j*np.array(row["imag_m_N"])
        np.testing.assert_allclose(correction, q.T@(loads[:, 0]-a@q[:, 0]))
        difference = loads.T@(exact[:, 0]-q[:, 0])
        self.assertTrue(np.all(abs(difference-correction) < row["remainder_m_N"]))
        self.assertTrue(np.all(abs(difference) < row["radius_m_N"]))
