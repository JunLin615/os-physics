from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_compliance import bracket, complementary, gram, overlap, potential


class ContinuumWork(unittest.TestCase):
    def test_exact_strip(self):
        a, b = Q(-3, 20), Q(1, 4)
        self.assertEqual(overlap(a, a), Q(1, 12500))
        self.assertEqual(overlap(a, b), Q(1, 100000))
        energy, weights = complementary([a, b])
        self.assertEqual(weights, [Q(-5, 2), Q(5, 2)])
        self.assertEqual(energy, Q(25, 4)*(gram(a, a)+gram(b, b)-2*gram(a, b)))
        for bad in ([a, a], [a, b+Q(1, 1000)], [a-Q(1, 1000), b]):
            with self.assertRaises(ValueError):
                complementary(bad)

    def test_variational_order(self):
        self.assertEqual(potential(1, scale=1), 0)
        coarse, fine = bracket(1, 3), bracket(2, 5)
        self.assertLess(Q(coarse["lower_m_N"]), Q(fine["lower_m_N"]))
        self.assertGreater(Q(coarse["upper_m_N"]), Q(fine["upper_m_N"]))
        self.assertLess(Q(fine["lower_m_N"]), Q(fine["upper_m_N"]))
        self.assertIsInstance(complementary([0, Q(1, 5)])[0], Q)
