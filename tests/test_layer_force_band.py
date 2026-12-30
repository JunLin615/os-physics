from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_force_band import band


class ForceBand(unittest.TestCase):
    def test_shift_despite_perfect_local_agreement(self):
        matrix = np.eye(4, dtype=int)*Q(1)
        def constant(p):
            row = 9*p*matrix[0]
            return list(range(4)), matrix, row, row, Q()
        result = band([constant(2), constant(-3)])
        self.assertEqual(result["difference_Pa"], [0, 0, -5])
        self.assertEqual(result["tolerance_Pa"], [5, 5])
        a, b = result["observations"]
        self.assertEqual(a["direct_Pa"], 2)
        self.assertEqual(b["work_Pa"], -3)
        self.assertAlmostEqual(b["clamp_x_N"]/result["weighted_area_m2"], 3)

    def test_missing_or_changed_aperture(self):
        with self.assertRaises(ValueError):
            band([])
        row = np.full(4, Q())
        matrix = np.eye(4, dtype=int)*Q(1)
        with self.assertRaisesRegex(ValueError, "aperture"):
            band([([1], matrix, row, row, Q()), ([2], matrix, row, row, Q())])
