from fractions import Fraction as Q
import math
import unittest
from unittest.mock import patch

from benchmarks.base_probe_exact_residual import study


class LocalResidual(unittest.TestCase):
    def test_constant_envelope_includes_pre_exposure_and_first_window(self):
        with patch("benchmarks.base_probe_exact_residual.work", side_effect=[Q(1)]+[Q(0)]*29):
            rows = study(2, 1, 1, 2)["rows"]
        for row, a, b in zip(rows, (2, 9), (9, 30), strict=True):
            expected = 1-5*(math.exp(-a/5)-math.exp(-b/5))/(b-a)
            self.assertAlmostEqual(float(Q(row["filtered_m"])/Q(row["bound_m"])), expected, places=14)
            self.assertEqual(row["unfiltered_m"], row["bound_m"])

    def test_local_nested(self):
        for row in study(2, 1, 1, 2)["rows"]:
            self.assertLess(Q(row["filtered_m"]), Q(row["unfiltered_m"]))
            self.assertLess(Q(row["unfiltered_m"]), Q(row["bound_m"]))
            a, b = map(Q, row["enclosure_m"])
            x, y = map(Q, row["filtered_enclosure_m"])
            self.assertTrue(a < x < 0 < y < b)
