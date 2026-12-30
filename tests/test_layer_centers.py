from fractions import Fraction as Q
import unittest

from benchmarks.layer_centers import feasible, study


class Centers(unittest.TestCase):
    def test_axes_alone_insufficient(self):
        rows = [(Q(1), (0, 0)), (Q(1), (1, 0)), (Q(1), (0, 1))]
        self.assertTrue(feasible(rows, Q(1), (Q(1, 2), Q(1, 2)))["feasible"])
        miss = feasible(rows, Q(1), (Q(3, 4), Q(3, 4)))
        self.assertEqual(miss["limits"], [0, 1])
        self.assertEqual(miss["requested"], Q(3, 2))

    def test_line_and_capacity(self):
        rows = [(Q(1), (0, 0)), (Q(2), (1, 1))]
        self.assertTrue(feasible(rows, Q(2), (Q(1, 2), Q(1, 2)))["feasible"])
        self.assertFalse(feasible(rows, Q(2), (Q(1, 2), Q(3, 4)))["feasible"])
        self.assertFalse(feasible(rows, Q(2), (0, 0))["feasible"])
        self.assertEqual(feasible(rows, Q(4), (1, 1))["reason"], "area")

    def test_refinement(self):
        coarse = list(study(4, (1, 1)))
        self.assertEqual([r["feasible"] for r in coarse], [False, True, True, False])
        self.assertEqual(coarse[0]["limits"][0]-coarse[0]["requested"], Q(1, 15))
        self.assertTrue(all(r["feasible"] for r in study(8, (1, 1))))
