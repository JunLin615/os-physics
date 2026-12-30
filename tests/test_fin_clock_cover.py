from fractions import Fraction as Q
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fin_clock_cover import children, feasible, root
from benchmarks.fin_clock_domain import search


class ClockCover(unittest.TestCase):
    def test_initial_limits_and_witness(self):
        self.assertEqual(Q(.14)-Q(.12)-Q(.02), Q(5, 2**58))
        self.assertEqual(Q(.12+.02/2)-Q(.12-.02/2)-Q(.02), Q(2, 2**59))
        centre, half = root()
        low, high = feasible([-1.]*3), feasible([100.]*3)
        for axis, (a, b) in enumerate(((".1", ".14"), ("0", "40"), ("-.5", ".5"))):
            c, r = Q(centre[axis]), Q(half[axis])
            self.assertLessEqual(c-r, min(Q(a), Q(float(a))))
            self.assertGreaterEqual(c+r, max(Q(b), Q(float(b))))
            self.assertGreaterEqual(Q(low[axis]), max(Q(a), Q(float(a))))
            self.assertLessEqual(Q(high[axis]), min(Q(b), Q(float(b))))

    def test_repeated_splits(self):
        boxes = [root()]
        for j in range(10):
            axis = (0, 2, 1, 0)[j % 4]
            new = []
            for centre, half in boxes:
                c, r = Q(centre[axis]), Q(half[axis])
                pair = list(children(centre, half, axis))
                for (x, h), (lo, hi) in zip(pair, ((c-r, c), (c, c+r)), strict=True):
                    self.assertLessEqual(Q(x[axis])-Q(h[axis]), lo)
                    self.assertGreaterEqual(Q(x[axis])+Q(h[axis]), hi)
                    for k in set(range(3))-{axis}:
                        self.assertEqual(x[k], centre[k])
                        self.assertEqual(h[k], half[k])
                new.extend(pair)
            boxes = new
        with self.assertRaises(ArithmeticError):
            list(children(np.ones(3), np.full(3, 1e-30), 0))

    def test_search_uses_cover_and_clips_witness(self):
        proposal = np.array([.14, 41., -.6])
        with patch("benchmarks.fin_clock_domain.witness", return_value={"residual_uK": 3.}) as check, \
                patch("benchmarks.fin_clock_domain.relax", return_value=(0., proposal)):
            box = search([], [], 1., 1, cover_time=True)
        self.assertEqual(box["pending"], 2)
        self.assertEqual(box["half_width"], root()[1].tolist())
        for call in check.call_args_list[1:]:
            np.testing.assert_array_equal(call.args[2], feasible(proposal))
