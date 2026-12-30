import unittest

import numpy as np

from os_physics.correlate import _channel_noise


def factor(cov, fit):
    names = list("abcd")[:len(cov)]
    return _channel_noise(dict(channels=names, covariance=cov), dict.fromkeys(names), fit)


class Contrast(unittest.TestCase):
    def test_one_ulp_independent_variance(self):
        common = .05**2
        c = np.eye(2)*1e-18+common
        represented = c[0,0]-common
        self.assertNotEqual(represented, 1e-18)
        for root in factor(c, [0,1]):
            self.assertAlmostEqual(np.linalg.norm([1,-1] @ root)**2/(2*represented), 1.)

    def test_reordered_held_duplicate(self):
        # Last channel repeats the first. Positive definite training subset.
        raw = np.array([[1.,2.,3.], [2.,-3.,1.], [-2.,0.,3.], [1.,2.,3.]])
        c = raw @ raw.T
        fit = [2,0,1]
        lower, root = factor(c, fit)
        np.testing.assert_array_equal(root[0], root[3])
        np.testing.assert_allclose(lower @ lower.T, c[np.ix_(fit,fit)], atol=1e-13)
        np.testing.assert_allclose(root @ root.T, c, atol=1e-13)
        with self.assertRaisesRegex(ValueError, "training"):
            factor(c, [0,3])

    def test_invalid_contrast(self):
        high = np.nextafter(1., 2.)
        with self.assertRaisesRegex(ValueError, "semidefinite"):
            factor([[1.,high], [high,1.]], [1])
