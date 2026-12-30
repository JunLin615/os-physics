import unittest
from unittest.mock import patch

import numpy as np

from os_physics.modal_design import _window_root


class WindowScreen(unittest.TestCase):
    def test_interleaved_pairs(self):
        # Each pair has eigenvalues 1 +/- correlation. The two estimator
        # probes may be nearly constant within each same-parity pair.
        for n in (4, 13):
            c = np.eye(n)
            c[0, 2] = c[2, 0] = 1.-1.e-8
            c[1, 3] = c[3, 1] = 1.-2.e-7
            with patch("scipy.linalg.lapack.dpocon", return_value=(4.e-8, 0)):
                root = _window_root(c)
            for i in (0, 1):
                a = c[i, i+2]
                self.assertAlmostEqual(root[i+2, i+2]**2/((1.-a)*(1.+a)), 1., places=14)

    def test_regular_dense(self):
        matrix = np.full((12, 12), .4)
        np.fill_diagonal(matrix, 1.)
        with patch("os_physics.modal_design._contrast_root", side_effect=AssertionError):
            np.testing.assert_array_equal(_window_root(matrix), np.linalg.cholesky(matrix))

    def test_bad_inverse_candidate(self):
        matrix = np.full((6, 6), .4)
        np.fill_diagonal(matrix, 1.)
        with patch("scipy.linalg.cho_solve", return_value=np.zeros_like(matrix)), \
             patch("os_physics.modal_design._contrast_root", side_effect=ValueError):
            with self.assertRaisesRegex(ValueError, "positive definite"):
                _window_root(matrix)
