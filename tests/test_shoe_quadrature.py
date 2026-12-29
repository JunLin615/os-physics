import unittest

import numpy as np

from benchmarks.shoe_quadrature import compare, rule, study


class ReverseOrder(unittest.TestCase):
    def test_centroids(self):
        weights = rule(9)
        self.assertEqual(weights.shape, (81,3))
        np.testing.assert_allclose(weights.mean(axis=0), [1/3]*3)
        np.testing.assert_allclose(weights.sum(axis=1), 1.)
        self.assertTrue((weights > 0).all())
        # At each point x>t for x seconds and 0>0 is always false.
        r = compare(weights, np.array([[0.,1.,0.],[-1.,0.,-1.]]), np.zeros((2,3)))
        np.testing.assert_allclose(r, [1/3,0.])

    def test_cross_check(self):
        data = study(counts=(128,), samples=4)
        self.assertLess(max(data["max_abs_s"][0]), 1e-4)
