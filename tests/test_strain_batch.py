from itertools import combinations
import unittest

import numpy as np

from os_physics._stiffness_law import volume_rule
from os_physics.solid import _quadratic_B


class Batch(unittest.TestCase):
    def test_quadratic_displacement(self):
        x = np.array([[0.,0.,0.], [2.,1.,0.], [0.,1.,1.], [1.,0.,1.]])
        inv = np.linalg.inv(np.column_stack((np.ones(4), x)))
        grad = inv[1:].T
        points = np.vstack((x, [x[list(edge)].mean(axis=0) for edge in combinations(range(4), 2)]))
        a, b, c = points.T
        # u=(xy, yz, zx) in engineering shear convention.
        u = np.column_stack((a*b, b*c, c*a)).ravel()
        q = np.array([q for q, _ in volume_rule()]).reshape(3, 9, 4)
        ops = _quadratic_B(grad, q)
        a, b, c = np.moveaxis(q @ x, -1, 0)
        expected = np.stack((b, c, a, a, b, c), axis=-1)
        np.testing.assert_allclose(ops @ u, expected, atol=1e-14)
        for batch, coords in zip(ops, q):
            for op, bary in zip(batch, coords):
                np.testing.assert_array_equal(op, _quadratic_B(grad, bary))
