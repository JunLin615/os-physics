import unittest

import numpy as np
from scipy.sparse import csr_matrix, eye

from benchmarks.registration_design import readings
from benchmarks.registration_full import RATE, direct


class FullPulse(unittest.TestCase):
    def test_free_motion_after_pulse(self):
        # Scaled q'' = base displacement. Integrating twice gives a quadratic
        # after the pulse. The mean includes the finite window variance.
        windows = np.array([[1.21, 1.41], [1.31, 1.46]])
        t = windows.mean(axis=1)-[0., .125]-1.
        omega = 2*np.pi
        exact = (1/6-1/omega**2+.5*t+.5*(t*t+np.diff(windows).ravel()**2/12))/omega
        expected = exact*[1., -.5]*1.e9/(.075*RATE**2)
        zero = csr_matrix((2, 2))
        params = eye(2), zero, zero, np.eye(2)*RATE**2, np.eye(2), windows, [0.]
        coarse, fine = [direct(*params, n) for n in (32, 64)]
        np.testing.assert_allclose(fine, expected, rtol=1.e-7)
        self.assertLess(np.linalg.norm(fine-expected), np.linalg.norm(coarse-expected)/12)

    def test_distinct_gates_and_coupled_mass(self):
        mass = csr_matrix([[3., 1.], [1., 2.]])
        k = csr_matrix([[3., -1.], [-1., 2.]])
        c = csr_matrix([[.2, -.1], [-.1, .3]])
        taps = np.array([[.4, .6], [.7, .3]])
        load = np.array([[4., 0.], [-2., 1.]])
        windows = np.array([[.93, 1.15], [1.01, 1.29]])
        shifts = [-.35, 0., .23]
        mat = np.zeros((10, 10))
        mat[:2, 2:4] = mat[4:6, 6:8] = np.eye(2)
        mat[8:, :2] = taps
        mat[2:4, :6] = np.linalg.solve(
            mass.toarray(), np.hstack((-k.toarray(), -c.toarray(), load)))
        params = mass, k*RATE**2, c*RATE, load*RATE**2, taps, windows, shifts
        np.testing.assert_allclose(direct(*params, 128), readings(mat, windows, shifts),
                                   rtol=1.e-7, atol=1.e-7)
        with self.assertRaises(ValueError):
            direct(*params, 35)
        with self.assertRaises(ValueError):
            direct(*params[:-1], [-1.], 64)

    def test_changed_frequency_at_fixed_acceleration(self):
        from benchmarks.registration_band import integrate, rescale
        mat = np.zeros((10, 10))
        mat[:2, 2:4] = mat[2:4, 4:6] = mat[4:6, 6:8] = mat[8:, :2] = np.eye(2)
        mat[2:4, :4] = [[-3., 1., -.2, .1], [1., -2., .1, -.3]]
        gates = np.array([[[.91, 1.15], [1.32, 1.38]], [[1.4, 1.5], [1.65, 1.8]]])
        rate = 3*RATE
        actual = integrate(eye(2), -csr_matrix(mat[2:4, :2])*RATE**2,
                           -csr_matrix(mat[2:4, 2:4])*RATE, np.eye(2)*RATE**2,
                           np.eye(2), gates, 128, rate)
        expected = np.concatenate([readings(rescale(mat, rate), pair, [0.]) for pair in gates])
        np.testing.assert_allclose(actual, expected, rtol=1.e-7)
        with self.assertRaises(ValueError):
            rescale(mat, 0)
