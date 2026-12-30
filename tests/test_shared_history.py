import json
from pathlib import Path
import unittest

import mpmath as mp

from os_physics import solve


class SharedHistory(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/shared_history.json"
        self.data = json.loads(path.read_text())
        self.last = self.data["segments"][-1]

    def check(self, span, value):
        self.assertLessEqual(mp.mpf(span[0]), value)
        self.assertGreaterEqual(mp.mpf(span[1]), value)

    def test_inflection(self):
        result = solve(self.data)["mode_references"]
        joint, separate = (result[k][-1] for k in ("joint", "separate"))
        a, b = joint["end_range_J"]
        c, d = separate["end_range_J"]
        self.assertLess(b-a, (d-c)/3)
        with mp.workdps(60):
            # Integrate signed Green functions on actual powered windows.
            for start in (0, .0625, .125, .25):
                def integral(f):
                    return 2*sum(mp.quad(f, [u, u+.25]) for u in (start, .75-start))
                x = integral(lambda t: mp.exp(t-1))
                y = integral(lambda t: mp.exp(t-3)-mp.exp(2*t-2)/16)
                self.check(joint["end_range_J"], y)
                self.check(joint["integral_range_J_s"], (x-1/16-y)/2)

    def test_cancellation(self):
        import math
        self.last.update(conductance_W_K=[[1]], impulses_J=[[-math.exp(-1)]])
        result = solve(self.data)["mode_references"]
        span = result["joint"][-1]["end_range_J"]
        self.assertLess(max(map(abs, span)), 1e-16)
        self.assertGreater(result["separate"][-1]["end_range_J"][1], .01)

    def test_zero_rate_and_instant(self):
        self.data["initial_rise_K"] = [2]
        for segment in self.data["segments"]:
            segment["conductance_W_K"] = [[0]]
        self.data["segments"].append(dict(duration_s=1, conductance_W_K=[[0]],
                                           offsets_s=[.25], impulses_J=[[2]]))
        result = solve(self.data)["mode_references"]["joint"]
        self.assertEqual(result[-1]["end_range_J"], [4.9375]*2)
        self.assertEqual(result[-1]["integral_range_J_s"], [4.4375]*2)

    def test_shape_and_flags(self):
        joint = self.data["mode_references"]["joint"]
        joint["shared"] = True
        with self.assertRaises(ValueError):
            solve(self.data)
        del joint["shared"]
        self.last["max_rate_per_s"] = [4]
        with self.assertRaisesRegex(ValueError, "same relative"):
            solve(self.data)
