import unittest

import numpy as np

from benchmarks.feedback_solid import illuminate, prism, rule, study


class PrismRule(unittest.TestCase):
    def test_triangle_moments(self):
        for order in (None, 2, 3, 4):
            b, w = rule(order)
            self.assertTrue((w > 0).all())
            np.testing.assert_allclose(w @ b, 1/3)
            np.testing.assert_allclose(b.T @ (w[:, None]*b), (1+np.eye(3))/12)
        with self.assertRaises(ValueError):
            rule(1)

    def test_reference_is_preserved(self):
        case = prism(4, 2)
        x = np.array(case["structure"]["nodes_m"])
        for order in (2, 3, 4):
            values = illuminate(case, np.zeros_like(x), np.full(len(x), 300.), .2, order=order)[-1]
            self.assertGreater(len(values), 0)
            np.testing.assert_array_equal(values, 300.)

    def test_optical_mismatch_retained(self):
        calls = []

        def incomplete(requests):
            calls.append(len(requests))
            return []

        result = study(1, 1, order=3, optical=incomplete)
        self.assertEqual(calls, [result["trace"][-1]["rays"]])
        self.assertEqual(calls[0] % 9, 0)
        self.assertIn("missing beam", result["live_unresolved"])
        self.assertGreater(result["peak_K"], 300.)
        self.assertNotIn("live_delta_K", result)
