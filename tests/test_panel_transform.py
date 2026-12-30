import unittest

import numpy as np

from benchmarks.panel_sink import compare as tensor, network
from benchmarks.panel_transform import compare, invert, trace


class BoundaryCheck(unittest.TestCase):
    def test_known_lag(self):
        for t in (.0001, .005, .1, 5.):
            value = invert(lambda s: 1/(s*(1+.005*s)), t)
            self.assertAlmostEqual(value, -np.expm1(-200*t), places=8)

    def test_complex_gain(self):
        for sink, wire, shield in ((0., 0., False), (1000., .002, True)):
            M, K, q = network(6, 10, sink, wire, shield)
            response = trace(64, sink, wire, shield)
            for s in (.01, .1+1j, 10+20j):
                ref = np.linalg.solve(s*M+K, q)[-1]/s
                self.assertLess(abs(response(s)/ref-1), .002)

    def test_pulse(self):
        row = compare(32, crossings=True)
        ref = tensor(8, 20)
        for key in ("switch_K", "final_K", "late_K"):
            self.assertAlmostEqual(row[key], ref[key], delta=1e-4)
        on, off = row["bracketed_s"]
        self.assertAlmostEqual(off-on, ref["hot_s"][0], delta=5e-5)
        self.assertEqual(compare(16, threshold=.6, crossings=True)["bracketed_s"], [None, None])
