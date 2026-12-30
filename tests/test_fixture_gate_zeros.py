from fractions import Fraction as F
import unittest

from benchmarks.fixture_gate_zeros import locate
from test_fixture_pulse_exposure import trace


class GateZeros(unittest.TestCase):
    def traces(self, a, b, c):
        return dict(time=trace([0, 3], 0, 0, 0), both=trace([0, 3], a, b, c))

    def solve(self, a, b, c, **settings):
        return locate(self.traces(a, b, c), 0, 2, 1, contrast="space_at_fine_time", **settings)

    def test_two_interior_roots_and_budget(self):
        # Unit-width average of 3t²-9t+6.5-1/3 equals 3(t-1)²-1/3.
        args = F(13, 2)-F(1, 3), -9, 3
        out = self.solve(*args)
        self.assertNotIn("unresolved", out)
        self.assertEqual(len(out["zeros"]), 2)
        for row, root in zip(out["zeros"], (F(2, 3), F(4, 3))):
            a, b = map(F, row["exact_s"])
            self.assertLess(a, root)
            self.assertLess(root, b)
            self.assertLessEqual(b-a, F(1e-12))
            self.assertEqual(row["kind"], "crossing")
        self.assertIn("unresolved", self.solve(*args, budget=0))

    def test_repeated_endpoint_and_flat(self):
        self.assertEqual(self.solve(6.5, -9, 3)["zeros"][0]["exact_s"], ["1", "1"])
        self.assertEqual(self.solve(-.5, 1, 0)["zeros"][0]["exact_s"], ["0", "0"])
        self.assertEqual(self.solve(0, 0, 0)["zeros"][0]["kind"], "zero_interval")
        self.assertEqual(self.solve(7, -9, 3)["zeros"], [])
        # Non-dyadic double root must survive as unresolved.
        self.assertIn("unresolved", self.solve(F(11, 6), -5, 3))
