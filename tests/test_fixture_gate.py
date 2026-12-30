from fractions import Fraction as F
import unittest

from benchmarks.fixture_gate import slide
from test_fixture_pulse_exposure import trace


class Trigger(unittest.TestCase):
    def test_interior_trigger_and_outward_conversion(self):
        traces = {k: trace([0, 2], 0, 0, 0) for k in ("base", "time", "space")}
        traces["both"] = trace([0, 2], 0, 2, -1)
        # Mean 1-(start+1/4-1)^2-(1/2)^2/12.
        args = traces, 0, 1.5, .5
        r = slide(*args, tolerance_nrad=0.)
        self.assertNotIn("unresolved", r)
        self.assertEqual(F(r["sampled_max_start_s"]), F(3, 4))
        for name, expected in (("minimum_nrad", F(5, 12)), ("maximum_nrad", F(47, 48))):
            lo, hi = r[name]
            self.assertLessEqual(lo, expected)
            self.assertGreaterEqual(hi, expected)
        self.assertIn("unresolved", slide(*args, budget=0))

    def test_shifted_anchor_breaks_and_coverage(self):
        traces = {k: trace([0, 1, 2], 0, 0, 0) for k in ("base", "time", "space", "both")}
        traces["space"][1]["tilt_nrad"] = 2.
        r = slide(traces, 0, 1.5, .5, budget=0)
        self.assertEqual(r["minimum_nrad"], [-2., -2.])
        self.assertEqual(r["maximum_nrad"], [0., 0.])
        for first, last, width in [(0, 1.6, .5), (-.1, 1, .3), (0, 1, 0)]:
            with self.assertRaises(ValueError):
                slide(traces, first, last, width)
