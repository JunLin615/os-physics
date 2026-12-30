import unittest
from unittest.mock import patch

import numpy as np

from os_physics.correlate import _contrast_root
from os_physics.modal_design import _dense_window_root, _window_root


class DenseWindow(unittest.TestCase):
    def test_uneven_overlaps(self):
        t = np.arange(41)**2
        c = 1.-2.**-35*abs(t[:, None]-t)
        with patch("os_physics.modal_design._contrast_root", side_effect=AssertionError):
            root = _window_root(c)
        np.testing.assert_array_equal(root, _contrast_root(c, range(len(t)))[0])
        variance = (np.diff(root, axis=0)**2).sum(axis=1)
        np.testing.assert_allclose(variance, np.diff(t)*2.**-34, rtol=3.e-15)

    def test_asymmetric_rounding(self):
        c = 1.-np.array([[0, 1, 4], [1, 0, 3], [4, 3, 0]])*2.**-42
        c[2, 1] = np.nextafter(c[2, 1], 0.)
        np.testing.assert_array_equal(_window_root(c), _contrast_root(c, range(3))[0])

    def test_nonpositive_final_minor(self):
        for b in (1., np.nextafter(1., 2.)):
            with self.assertRaisesRegex(ValueError, "positive definite"):
                _window_root(np.array([[1., .25, .25], [.25, 1., b], [.25, b, 1.]]))

    def test_mixed_scales(self):
        rng = np.random.default_rng(423)
        a = rng.normal(size=(13, 15))
        c = a @ a.T
        np.testing.assert_array_equal(_dense_window_root(c), _contrast_root(c, range(13))[0])
