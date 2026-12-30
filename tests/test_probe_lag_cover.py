from fractions import Fraction as F
import math
import unittest

from benchmarks.probe_lag_cover import request
from os_physics.probe_step import solve


class LagCover(unittest.TestCase):
    def test_partition(self):
        case = request(3)
        result = solve(case)
        intervals = sorted(row["lag_scales"][1] for row in result["leaves"])
        self.assertEqual(intervals[0][0], .99)
        self.assertEqual(intervals[-1][-1], 1.01)
        for left, right in zip(intervals, intervals[1:]):
            self.assertEqual(left[1], right[0])
        self.assertTrue(result["counts"]["excluded"])
        self.assertFalse(result["excluded"])
        self.assertEqual(sum(result["counts"].values()), len(intervals))

    def test_rectangle_area_and_clock(self):
        case = request(2)
        opts = case["options"]
        opts.update(lag_scales=[[.99, 1.01], [.99, 1.01]])
        def area(box):
            return math.prod(F(b)-F(a) for a, b in box)
        rows = solve(case)["leaves"]
        self.assertEqual(sum(area(r["lag_scales"]) for r in rows), area(opts["lag_scales"]))
        opts["lag_scales"] = [[1., 1.]]*2
        row, = solve(case)["leaves"]
        self.assertEqual(row["state"], "feasible")
        self.assertEqual(len(row["clock"]["uniform"]["runs"]), 2)
        opts["lag_levels"] = -1
        with self.assertRaises(ValueError):
            solve(case)
