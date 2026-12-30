from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_exact_residual import study
from benchmarks.base_probe_rectangular import Average


class Rectangular(unittest.TestCase):
    def test_step_and_release(self):
        window = Average(2)
        expected = [(0, Q(1, 2)), (Q(1, 2), Q(1, 2)), (Q(1, 2), 0), (0, 0)]
        for i, (a, b) in enumerate(expected):
            values = window.push({(0,): 1} if i == 0 else {})
            self.assertEqual(sum((-1)**k[0]*v for k, v in values.items()), a)
            self.assertEqual(sum(values.values()), b)

    def test_quadratic_primitive_and_delayed_cancel(self):
        window = Average(1)
        poly = {(3, 0): Q(1, 3), (3, 2): Q(2, 3)}  # x^2
        left = window.push(poly)
        self.assertEqual(left[3, 0], Q(1, 6))
        self.assertEqual(left[3, 1], Q(1, 10))
        self.assertEqual(left[3, 3], Q(1, 15))
        self.assertEqual(window.push(poly), {(3, 0): Q(1, 3), (3, 1): Q(0), (3, 3): Q(0)})
        with self.assertRaises(ValueError):
            Average(0)

    def test_causal_contraction(self):
        result = study(2, 1, 1, 2, airy=1, average=True)
        for row in result["rows"]:
            self.assertLess(Q(row["averaged_work_J_s"]), Q(row["work_J_s"]))
            self.assertLess(Q(row["averaged_bound_m"]), Q(row["filtered_m"]))
            self.assertLess(Q(row["best_enclosure_m"][0]), 0)
            self.assertGreater(Q(row["best_enclosure_m"][1]), 0)
