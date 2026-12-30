"""Sensor covariance under reflection with a rotated readout axis."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_reflect import basis, paths, reflection, sensor


class Reflection(unittest.TestCase):
    def test_mirror(self):
        order, signs = reflection(12, 7, 7)
        np.testing.assert_array_equal(order[order], np.arange(len(order)))
        np.testing.assert_array_equal(signs[order]*signs, 1.)
        axis = [.2, -.4, .3]
        intervals = paths((25, 50, 75))
        row = sensor(basis([25, 50, 50]), axis, intervals, False)
        opposite = sensor(basis([50, 50, 75]), axis, intervals, True)
        np.testing.assert_allclose(opposite[:, order]*signs, row, atol=1e-12, rtol=0)
        self.assertGreater(abs(opposite[:, order]-row).max(), 1e-4)
