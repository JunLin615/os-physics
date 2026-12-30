import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import erfc

from benchmarks.shoe_partner_clock import clock
from benchmarks.shoe_partner_kernel import D, L, S, YIELD, average_tail, compare, estimate, lag_tail


class Edge(unittest.TestCase):
    def test_offset_and_lag_primitive(self):
        for x in (0., 1e-6, .0001):
            for t in (1e-8, .0001):
                scale = np.sqrt(4*D*t)
                value = quad(lambda q: .5*erfc((x+q*YIELD)/scale), 1., 2.)[0]
                self.assertAlmostEqual(value, average_tail(x, scale), delta=2e-12)
        for a, b, x in [(0., 1e-6, 0.), (1e-5, 3e-5, 1e-5)]:
            lo, hi = lag_tail(np.array([a]), np.array([b]), np.array([x]), 16)
            integral = quad(lambda y: S*average_tail(x, 2*np.sqrt(D)*y),
                            np.sqrt(a), np.sqrt(b), epsabs=1e-13)[0]
            self.assertLess(lo[0], integral)
            self.assertLess(integral, hi[0])

    def test_independent_clock(self):
        for d in (3*YIELD, .002, L):
            for share in (0., .872, 1.):
                lo, hi = clock(d, share, bins=32)["shoe_out_J"]
                a, b = estimate(d, share, bins=32)["shoe_out_J"]
                self.assertLess(a, b)
                self.assertLessEqual(max(lo, a), min(hi, b))

    def test_separation_and_unresolved(self):
        result = compare(512)
        self.assertTrue(result["excludes_zero"])
        lo, hi = result["continuous_minus_clock_J"]
        self.assertGreater(lo, .08e-9)
        self.assertLess(hi, .22e-9)
        self.assertLess(lo, hi)
        self.assertFalse(compare(2048, panels=4096, strips=8)["excludes_zero"])
        for bad in (dict(panels=False), dict(distance=2*YIELD), dict(share=np.nan),
                    dict(strips=0), dict(bins=0)):
            with self.assertRaises(ValueError):
                estimate(**bad)
