import unittest
from unittest.mock import patch

from benchmarks.shoe_partner_grazing import coverage
from test_partner_work import square


class Coverage(unittest.TestCase):
    def test_translation(self):
        rows = square([-1., .3, 0.])
        result = coverage(rows)
        self.assertAlmostEqual(result["area_m2"], .7)
        self.assertFalse(result["off_chart"])
        with self.assertRaises(ValueError):
            coverage(rows[:1])

    def test_retain_each_mismatch(self):
        rows = square([-1., .3, 0.])
        with patch("benchmarks.shoe_partner_grazing.crossings",
                   return_value=[dict(face=None, start_s=.75)]):
            result = coverage(rows)
        self.assertEqual(len(result["off_chart"]), result["points"])
        self.assertAlmostEqual(result["outside_m2"], .7)
        self.assertAlmostEqual(result["outside_cap_N"], .14)
        self.assertTrue(all(p["outside_fraction"] == .25 for p in result["off_chart"]))

    def test_binary_endpoint(self):
        from math import nextafter
        from benchmarks.shoe_partner_grazing import exact_endpoint

        triangle = [[1., 0.], [2., 0.], [1., 1.]]
        # The left edge is y=1. An unnormalized sum can land one ulp
        # to its left even with weights on that same edge.
        y = nextafter(1., 0.)
        result = exact_endpoint([y, .5], [y-.5, 0., .5], triangle, triangle, [[0, 1, 2]])
        self.assertEqual(result, dict(stored="outside", normalized="on_edge"))
        result = exact_endpoint([1.25, .5], [.25, .25, .5], triangle, triangle, [[0, 1, 2]])
        self.assertEqual(result, dict(stored="inside", normalized="inside"))
