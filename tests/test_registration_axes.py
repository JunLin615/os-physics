import unittest

import numpy as np

from benchmarks.registration_axes import contrasts, newmark, RATE
from benchmarks.registration_design import readings


class DirectionalRefinement(unittest.TestCase):
    def test_mixed_effects(self):
        values = {"": 10, "x": 11, "y": 12, "z": 13,
                  "xy": 17, "xz": 14, "yz": 15, "xyz": 25}
        effects = contrasts({key: np.array([v]) for key, v in values.items()})
        self.assertEqual(effects, dict(x=[1], y=[2], z=[3], xy=[4], xz=[0], yz=[0], xyz=[5]))

    def test_free_response_and_gate_average(self):
        # q'' = base displacement. After the pulse, q is quadratic.
        mat = np.zeros((10, 10))
        mat[:2, 2:4] = mat[2:4, 4:6] = mat[4:6, 6:8] = mat[8:, :2] = np.eye(2)
        windows = np.array([[1.2, 1.4], [1.3, 1.45]])
        t = windows.mean(axis=1)-[0., .125]-1.
        omega = 2*np.pi
        exact = (1/6-1/omega**2+.5*t+.5*(t*t+np.diff(windows).ravel()**2/12))/omega
        expected = exact*[1., -.5]*1.e9/(.075*RATE**2)
        coarse, fine = [newmark(mat, windows, [0.], n) for n in (128, 512)]
        np.testing.assert_allclose(fine, expected, rtol=4.e-6)
        self.assertLess(np.linalg.norm(fine-expected), np.linalg.norm(coarse-expected)/14)

    def test_damped_coupled_and_shifted(self):
        mat = np.zeros((10, 10))
        mat[:2, 2:4] = mat[2:4, 4:6] = mat[4:6, 6:8] = mat[8:, :2] = np.eye(2)
        mat[2:4, :4] = [[-3., 1., -.2, .1], [1., -2., .1, -.3]]
        windows = np.array([[.9, 1.1], [1., 1.25]])
        shifts = [-.35, .23]
        np.testing.assert_allclose(newmark(mat, windows, shifts, 1024),
                                   readings(mat, windows, shifts), rtol=1.e-5)
        with self.assertRaises(ValueError):
            newmark(mat, windows, [-1.], 32)
