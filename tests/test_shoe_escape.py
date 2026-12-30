from fractions import Fraction as F
import unittest

from benchmarks.shoe_escape import escape, BETA, FOLD


class Escape(unittest.TestCase):
    def test_fraction_iteration(self):
        for dt in (F(1, 4), F(2, 5), F(12, 25), FOLD-F(1, 10000)):
            q = 2_000_000/dt
            pressure = 5*BETA
            n = 0
            while pressure > q/3:
                pressure = BETA*(20*pressure/(q+pressure)-5)
                n += 1
            self.assertEqual(escape(dt)["warm_updates"], n)

    def test_precision_and_domain(self):
        step = FOLD-F(1, 10**10)
        self.assertEqual(escape(step)["warm_updates"], escape(step, 80)["warm_updates"])
        with self.assertRaises(ValueError):
            escape(FOLD)
