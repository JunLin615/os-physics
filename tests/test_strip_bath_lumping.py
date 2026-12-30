import unittest

import numpy as np

from benchmarks.shoe_strip_graded import _lump, compare
from os_physics.contact_heat import interval


class BathLumping(unittest.TestCase):
    def test_constant_and_power(self):
        x = [[0., 0., 0.], [0., 1., 0.], [0., 1., 1.]]
        for matrix in interval(x, [[0, 1, 2]], [-1., 2., 3.], [1., -.5, 0.], .01):
            diagonal = _lump(matrix)
            np.testing.assert_allclose(diagonal @ np.ones(3), matrix @ np.ones(3))
            u = np.array([1., 2., 3.])
            self.assertAlmostEqual(sum(diagonal @ u), sum(matrix @ u), delta=1e-16)
            self.assertGreater(np.linalg.norm(diagonal @ u-matrix @ u), 0.)

    def test_local_ledger(self):
        for lump in (False, True):
            r = compare(False, bins=2, depths=(2,), lump_bath=lump)
            item, = r["cases"]
            self.assertLess(abs(item["minimum_node"]["residual_J"]), 1e-19)
            self.assertLess(abs(item["balance_defect_J"]), 1e-19)
