from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_tiles import overlap, solve, work
from benchmarks.base_probe_fan import fan, work as full


class TiledWork(unittest.TestCase):
    def test_full_patch_and_disjoint_tiles(self):
        v, w = (Q(0), Q(1, 4)), (Q(1, 5), Q(-1, 10))
        self.assertEqual(work((0, 0, *v), (0, 0, *w), Q(1, 50)), full(v, w))
        self.assertEqual(overlap((0, 0, *v), (0, Q(1, 100), *v), Q(1, 100)), 0)
        self.assertEqual(Q(solve(1, 3)["upper_m_N"]), fan(3)[0])

    def test_non_nested_trial_can_worsen(self):
        base = Q(solve(1, 4)["upper_m_N"])
        self.assertLess(Q(solve(2, 4)["upper_m_N"]), base)
        self.assertGreater(Q(solve(2, 4, spread=True)["upper_m_N"]), base)
