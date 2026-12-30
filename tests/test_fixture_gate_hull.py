from fractions import Fraction as F
import unittest

from benchmarks.fixture_gate_signs import _conflict, _durations, _patterns
from test_fixture_pulse_exposure import trace


class CommonControls(unittest.TestCase):
    def test_equal_blend_and_tight_contact(self):
        self.assertTrue(_conflict([1, -1], [-1, 1]))
        self.assertFalse(_conflict([1, -1], [-1, 2]))
        self.assertFalse(_conflict([1, -1], [1, -2]))
        self.assertEqual(_durations([(F(0), F(3)), (F(0), F(6)), (F(1), F(10))]),
                         [3, 6, 9, 4, 5, 7, 8, 7, 5, 6])

    def test_shifted_linear_means_cannot_overlap(self):
        zero = trace([0, 5], 0, 0, 0)
        pairs = [(zero, trace([0, 5], a, b, 0)) for a, b in ((-1.5, 1), (2.25, -1))]
        # The admissible midpoint interval has length 0.75. Two
        # endpoint offsets move the midpoint by +/-0.5 while
        # shortening/lengthening the respective widths by 0.25.
        offsets = [(0, 0), (F(-3, 8), F(-5, 8)), (F(3, 8), F(5, 8))]
        r = _patterns(pairs, 0.5, 2.5, .5, 1, 0, 0, offsets)
        row = next(x for x in r["patterns"] if x["signs"] == (1, 1))
        self.assertEqual(row["status"], "excluded")
