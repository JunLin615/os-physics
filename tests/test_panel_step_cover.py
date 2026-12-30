from fractions import Fraction as F
import math
import unittest

from benchmarks.panel_step_cover import cover, halves
from benchmarks.panel_probe_step import synthetic


class StepCover(unittest.TestCase):
    def test_excluded_and_retained_tile_domain(self):
        record = synthetic(error_K=1.e-4)
        r = cover(record, .003, levels=3)
        self.assertFalse(r["excluded"])
        self.assertGreater(sum(r["excluded_by_depth"]), 0)
        self.assertEqual(sum(F(k, 4**n) for n, k in enumerate(r["excluded_by_depth"]))+
                         sum(F(1, 4**b["depth"]) for b in r["retained"]), 1)
        self.assertTrue(any(b["spread_s"][0] <= .001 <= b["spread_s"][1] and
                            b["fast_weight"][0] <= .75 <= b["fast_weight"][1]
                            for b in r["retained"]))
        self.assertEqual(r["witnesses"], 0)

    def test_points_and_collapsed_axes(self):
        record = synthetic(error_K=1.e-4)
        r = cover(record, .003, [.001]*2, [.75]*2)
        self.assertEqual(r["witnesses"], 1)
        self.assertEqual(r["retained"][0]["depth"], 0)
        bad = cover(record, .0031, [.001]*2, [.75]*2)
        self.assertTrue(bad["excluded"])
        self.assertNotIn("outer", bad)
        a = math.nextafter(1., 0.)
        self.assertEqual(len(halves((a, 1.))), 1)
        with self.assertRaises(ValueError):
            cover(record, .003, levels=-1)
