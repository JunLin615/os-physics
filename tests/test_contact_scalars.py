from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.contact_range import contact_moments, contact_range


class ScalarTests(unittest.TestCase):
    def test_fixed_width_intermediate(self):
        values = np.array([0, 0, 0, 2**62, 0, 0], dtype=np.int64)
        self.assertEqual(contact_range(values, 0), (0, 2**62))
        result = contact_moments(values, 0, depth=0)
        self.assertEqual(result["mean_m"], (Q(2**62, 3),)*2)

    def test_binary_scalar_types(self):
        for dtype in (np.float16, np.float32, np.float64, np.longdouble):
            x = np.nextafter(dtype(1), dtype(2))
            spacing = Q(*x.as_integer_ratio())-1
            values = np.full(6, x, dtype=dtype)
            self.assertEqual(contact_range(values, dtype(1), node_error_m=dtype(0)),
                             (spacing, spacing))
            self.assertEqual(contact_moments(values, dtype(1), depth=0)["mean_m"],
                             (spacing, spacing))
