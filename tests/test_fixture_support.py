import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.fixture_support import extrema, holdout


class ShoeSupports(unittest.TestCase):
    def test_non_nested_affine(self):
        x, y = np.indices((4, 7))
        for n in (1, 2, 3, 4, 5):
            lo, hi = extrema((x-2*y)/3, n)
            j, i = np.indices((2*n+1, n+1)).reshape(2, -1)
            np.testing.assert_allclose(lo, (np.maximum(i-1, 0)-2*np.minimum(j+1, 2*n))/n,
                                       atol=1e-14)
            np.testing.assert_allclose(hi, (np.minimum(i+1, n)-2*np.maximum(j-1, 0))/n,
                                       atol=1e-14)

    def test_unsampled_diagonal(self):
        # -|x-y-.5| in normalized coordinates with a diagonal ridge on p=2.
        i, j = np.indices((3, 5))
        lo, hi = extrema(-abs(i-j-1)/2, 3)
        # Support of (2/3,0) extends to 1/3 in y. All four support corners
        # are negative, while the rising diagonal reaches zero within it.
        self.assertEqual(hi[2], 0.)
        self.assertAlmostEqual(lo[2], -.5)
        with self.assertRaises(ValueError):
            extrema(np.zeros((2, 2)), 1)

    def test_mask_on_signed_excess(self):
        points = np.array([[.0185, 0., 0.], [.0195, 0., 0.]])
        corners = np.tile([3.5, -2.5], (3, 1)).T
        row = holdout(corners, 1, points, np.ones(2), eye(2, format="csr"),
                      np.array([2., -1.]), 0.)
        self.assertAlmostEqual(row["reversed_W"], .05)
        self.assertEqual(row["protected"], 2)
        self.assertAlmostEqual(row["protected_l1_W"], 0.)
