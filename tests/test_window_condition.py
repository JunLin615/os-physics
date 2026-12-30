from fractions import Fraction
import unittest

import numpy as np

from os_physics.modal_design import _window_root


class Condition(unittest.TestCase):
    def test_predict_third_window(self):
        # Independent Toeplitz determinant ratio, using stored binary inputs.
        a = .9999999800000002
        b = .9999999200000032
        matrix = np.array([[1., a, b], [a, 1., a], [b, a, 1.]])
        x, y = map(Fraction, (a, b))
        pivot = (1-y)*(1+y-2*x*x)/(1-x*x)
        root = _window_root(matrix)
        self.assertAlmostEqual(root[-1, -1]**2/float(pivot), 1., places=14)

    def test_indefinite_by_one_spacing(self):
        high = np.nextafter(1., 2.)
        with self.assertRaisesRegex(ValueError, "window_correlation"):
            _window_root(np.array([[1., high], [high, 1.]]))

    def test_regular(self):
        matrix = np.array([[1., -.8], [-.8, 1.]])
        np.testing.assert_array_equal(_window_root(matrix), np.linalg.cholesky(matrix))
