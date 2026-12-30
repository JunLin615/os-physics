import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import toeplitz

from os_physics.correlate import _contrast_root
from os_physics.modal_design import _lag_root, _window_root


class LagRoot(unittest.TestCase):
    def test_general_lags(self):
        for lags in ([1., -.4, .2, .1, -.3], .91**np.arange(16),
                     np.cos(.7*np.arange(19))+np.eye(19)[0]*1.e-12):
            ref = _contrast_root(toeplitz(lags), range(len(lags)))[0]
            np.testing.assert_array_equal(_lag_root(lags), ref)

    def test_long_linear_lags(self):
        # Discrete moving average of width 2**35. Exact first difference
        # variance is 2/width, even at the far end of the record.
        n = 128
        step = 2.**-35
        matrix = toeplitz(1.-step*np.arange(n))
        with patch("os_physics.modal_design._contrast_root", side_effect=AssertionError):
            root = _window_root(matrix)
        diff = np.diff(root, axis=0)
        np.testing.assert_allclose(np.sum(diff**2, axis=1)/(2*step), 1., rtol=2.e-15)

    def test_last_pivot_zero_or_negative(self):
        # cos(pi*k/3) with its exact rank-two leading block.
        for b in (-.5, np.nextafter(-.5, -1.)):
            with self.assertRaisesRegex(ValueError, "positive definite"):
                _window_root(toeplitz([1., .5, b]))

    def test_nonstationary_one_spacing(self):
        c = toeplitz(1.-2.**-32*np.arange(6))
        c[-1, -1] = np.nextafter(1., 0.)
        with patch("os_physics.modal_design._lag_root", side_effect=AssertionError):
            np.testing.assert_array_equal(_window_root(c), _contrast_root(c, range(6))[0])
