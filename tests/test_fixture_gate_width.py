from fractions import Fraction as F
import unittest

from benchmarks.fixture_gate_width import _triangles, bounds
from test_fixture_pulse_exposure import trace


class GateWidth(unittest.TestCase):
    def test_clipping_preserves_strip_area(self):
        starts = list(map(F, (0, .5, 1, 2)))
        ends = list(map(F, (.25, .5, 1, 1.5, 2, 2.25, 3)))
        total = 0
        for tri in _triangles(starts, ends, F(1, 4), F(1)):
            (a, b), (c, d), (e, f) = tri
            area = ((c-a)*(f-b)-(e-a)*(d-b))/2
            self.assertGreater(area, 0)
            for x, y in tri:
                self.assertLessEqual(F(1, 4), y-x)
                self.assertLessEqual(y-x, 1)
            total += area
        self.assertEqual(total, F(3, 2))

    def test_interior_optimum_on_short_edge(self):
        traces = {k: trace([0, 2], 0, 0, 0) for k in ("base", "time", "space")}
        traces["both"] = trace([0, 2], 0, 2, -1)
        args = traces, 0, 1, .5, 1.
        r = bounds(*args)
        self.assertNotIn("unresolved", r)
        # The highest mean centers the shortest exposure on t=1.
        lo, hi = r["maximum_nrad"]
        self.assertLessEqual(lo, F(47, 48))
        self.assertGreaterEqual(hi, F(47, 48))
        self.assertLess(hi-lo, 1.01e-10)
        self.assertIn("unresolved", bounds(*args, budget=0, tolerance_nrad=0.))

    def test_anchor_jump_and_incomplete_coverage(self):
        traces = {k: trace([0, 1, 2], 0, 0, 0) for k in ("base", "time", "space", "both")}
        traces["time"][1]["tilt_nrad"] = 3.
        r = bounds(traces, 0., 1., .25, .75)
        self.assertEqual(r["minimum_nrad"], [-3., -3.])
        self.assertEqual(r["maximum_nrad"], [0., 0.])
        for width in (.25, 1.1):
            with self.assertRaises(ValueError):
                bounds(traces, 0., 1., .25, width)
