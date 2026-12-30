import unittest

from mpmath.ctx_iv import MPIntervalContext

from benchmarks.feedback_isolate import components
from benchmarks.feedback_pair_isolate import film, isolate
from benchmarks.feedback_pair_turn import balance


class PairBoxes(unittest.TestCase):
    def test_flux_identity(self):
        iv = MPIntervalContext()
        iv.dps = 32
        law = film(iv)
        for n in range(300, 361, 5):
            t = iv.mpf(n)
            (d, dd, _), (p, dp, _) = components(iv, t)
            v, g = law(t)
            for delta in (v-p/d, g-(dp-p/d*dd)/d):
                self.assertTrue(delta.a <= 0 <= delta.b)
                self.assertLess(abs(delta).b, 1.e-25)

    def test_both_sides(self):
        for split, count in [(".26672579", 3), (".26672599", 1)]:
            row = isolate(split)
            self.assertFalse(row["unresolved"] or row["unvisited_K"])
            self.assertEqual(len(row["roots"]), count)
            for root in row["roots"]:
                a, b = root["bracket_K"]
                self.assertLess(balance(a, float(split))*balance(b, float(split)), 0)
                self.assertEqual(balance(b, float(split)) > 0, root["rising"])

    def test_incomplete(self):
        self.assertEqual(isolate(".4", depth=0)["unresolved"], [[300., 360.]])
        self.assertEqual(len(isolate(".4", budget=1)["unvisited_K"]), 2)
        with self.assertRaises(ValueError):
            isolate("0")
