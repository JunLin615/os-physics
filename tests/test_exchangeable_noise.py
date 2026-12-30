import unittest

import numpy as np

from os_physics.correlate import _contrast_root


class Exchangeable(unittest.TestCase):
    def test_array_contrasts_and_order(self):
        n = 64
        c = np.eye(n)*1e-18 + .05**2
        ids = list(range(1, n, 2))
        lower, root = _contrast_root(c, ids)
        np.testing.assert_array_equal(lower, root[ids, :len(ids)])
        floor = 2*(c[0, 0]-c[1, 0])
        np.testing.assert_allclose(np.sum(np.diff(root, axis=0)**2, axis=1)/floor, 1., rtol=1e-14)

    def test_negative_common_boundary(self):
        c = np.eye(5)*1.25-.25
        _, root = _contrast_root(c, [3, 2, 4, 0])
        np.testing.assert_allclose(root @ root.T, c, atol=1e-15)
        self.assertTrue(np.all(root[:, -1] == 0))
        with self.assertRaisesRegex(ValueError, "training"):
            _contrast_root(c, range(5))
        with self.assertRaisesRegex(ValueError, "semidefinite"):
            _contrast_root(c-1.e-15, [0])

    def test_unequal_one_spacing(self):
        c = np.eye(5)*1e-18 + .05**2
        c[2, 2] = np.nextafter(c[2, 2], 1.)
        root = _contrast_root(c, [0, 3])[1]
        self.assertAlmostEqual(np.linalg.norm(root[0]-root[2])**2/
                               np.linalg.norm(root[0]-root[1])**2, 1.25)
