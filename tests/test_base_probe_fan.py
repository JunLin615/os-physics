import unittest
from fractions import Fraction as Q

from benchmarks.base_probe_compliance import gram
from benchmarks.base_probe_fan import fan, work


class FanWork(unittest.TestCase):
    def test_one_axis_limit(self):
        for a in (Q(-3, 20), Q(0), Q(1, 4)):
            for b in (Q(0), Q(1, 4)):
                self.assertEqual(work((Q(0), a), (Q(0), b)), gram(a, b))

    def test_exact_traction_after_coarse_rounding(self):
        for scale in (1, 10**9):
            energy, rays, weights = fan(3, scale)
            self.assertIsInstance(energy, Q)
            self.assertEqual(sum(weights), 0)
            self.assertEqual(sum(v[0]*c for v, c in zip(rays, weights)), 0)
            self.assertEqual(sum(v[1]*c for v, c in zip(rays, weights)), 1)
            for y, z in rays:
                self.assertTrue(Q(-1, 20) <= y <= Q(7, 20))
                self.assertTrue(Q(-3, 20) <= z <= Q(1, 4))
        self.assertLess(energy, Q(3, 1000))
        self.assertGreater(energy, Q(1, 3000))
