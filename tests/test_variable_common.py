import unittest

import numpy as np

from os_physics.correlate import _contrast_root


class VariableCommon(unittest.TestCase):
    def test_signed_correction(self):
        # Negative correction in the first channel, still positive definite.
        cov = np.array([[1., 2., 2.], [2., 9., 2.], [2., 2., 10.]])
        for order in ([0, 1, 2], [1, 2, 0]):
            _, root = _contrast_root(cov, order)
            np.testing.assert_allclose(root @ root.T, cov, atol=1.e-14)
        cov[0, 0] = .25
        with self.assertRaisesRegex(ValueError, "semidefinite"):
            _contrast_root(cov, [1, 2])

    def test_duplicate_holdout_before_independent(self):
        cov = np.ones((4, 4))
        cov[-1, -1] += 2.
        lower, root = _contrast_root(cov, [1])
        self.assertEqual(lower.item(), 1.)
        np.testing.assert_allclose(root @ root.T, cov)
        self.assertGreater(root[-1, -1], 0.)

    def test_independent_scales(self):
        n = 96
        common = .05**2
        local = np.spacing(common)*np.arange(1, n+1)
        cov = np.diag(local)+common
        lower, root = _contrast_root(cov, list(range(n-1, 0, -2)))
        self.assertEqual(len(lower), n//2)
        differences = np.diff(root, axis=0)
        np.testing.assert_allclose(np.sum(differences**2, axis=1)/(local[:-1]+local[1:]),
                                   1., rtol=3.e-15)
