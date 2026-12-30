import unittest

import numpy as np

from benchmarks.base_probe_brick_gates import square, study
from benchmarks.base_probe_signed_space import point


class Square(unittest.TestCase):
    def test_global_moments(self):
        axis = [0., .8, .6]
        vertex = (77, 54)
        np.testing.assert_array_equal(square(3, vertex, axis, width_mm=0),
                                      point(3, vertex, axis))
        row = square(3, vertex, axis, width_mm=4).reshape(3, 6, 4, 4)
        # Mean P2 in y times P1 in z. Each clamped axial mode is 2 at x=L.
        expected = 2*.8*(3*(.54**2+.04**2/3)-1)/2*.08
        np.testing.assert_allclose(row[1, :, 2, 1], expected, atol=1e-16, rtol=0)
        for width in (-1, 47, np.nan):
            with self.assertRaises(ValueError):
                square(3, vertex, axis, width_mm=width)

    def test_linear_face_mean_equals_center(self):
        out = study("Ritz", 1)
        self.assertEqual(len(out["square_minus_point_pm"]), 5)
        self.assertLess(max(map(abs, out["square_minus_point_pm"])), 1e-6)
        self.assertLess(max(map(abs, out["point"]["long_expm_minus_residues_pm"])), 1e-4)
