from fractions import Fraction as Q
import unittest

from benchmarks.replay_gap_clip import audit, moments


class Clipping(unittest.TestCase):
    def test_sign_cases(self):
        self.assertEqual(moments([0, 0, 0]), (0, 0))
        self.assertEqual(moments([0, 0, 3]), (1, 1))
        self.assertEqual(moments([-1, 0, 1]), (Q(1, 2), Q(1, 6)))
        self.assertEqual(moments([-1, -1, 1]), (Q(1, 4), Q(1, 12)))
        self.assertEqual(moments([1, -1, 1]), (Q(3, 4), Q(5, 12)))

    def test_consistent_integration(self):
        for offset in (-10000, -10, 25, 10000):
            row = audit(offset)
            ref = row["binary_projection"]
            self.assertAlmostEqual(ref["fraction"], row["reported"], places=13)
            self.assertAlmostEqual(ref["compression_N"], row["compression_N"], delta=1.e-21)
