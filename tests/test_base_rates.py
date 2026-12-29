import unittest

import numpy as np

from benchmarks.base_rates import bound, study


class EndpointRates(unittest.TestCase):
    def test_monotone_linear(self):
        # Reading is the separation, sensitive only to the middle rate.
        result = bound([0., .03], lambda t: -t, guard_rad=1e-12)
        self.assertTrue(result["first_decreasing"])
        for key, sign in (("minimum", -1), ("maximum", 1)):
            row = result[key]
            exact = .008*(1+sign*.002)
            self.assertLessEqual(row["range_rad"][0], exact)
            self.assertGreaterEqual(row["range_rad"][1], exact)
            self.assertAlmostEqual(row["rates_ppm"][1], sign*2000.)

    def test_stationary_interior(self):
        # First sample can be at a local maximum and the second at a
        # local minimum simultaneously in the interior of the clock domain.
        def signal(t):
            x = (t-.0105)/.004
            return x**3/3-x
        row = bound([0., .03], signal, guard_rad=1e-12)
        self.assertFalse(row["first_decreasing"])
        lo, hi = row["maximum"]["range_rad"]
        self.assertLess(lo, 4/3)
        self.assertGreaterEqual(hi, 4/3)
        self.assertLess(row["maximum"]["witness_rad"], 4/3-1e-6)

    def test_support_witness(self):
        run = study(1)
        self.assertTrue(run["first_decreasing"])
        self.assertGreater(run["maximum"]["witness_rad"], 53.29e-6)
        for key in ("minimum", "maximum"):
            row = run[key]
            x, y, z = np.array(row["rates_ppm"])*1e-6
            self.assertAlmostEqual(x+2*y+2*z, 0.)
            self.assertLessEqual(max(abs(x), abs(y), abs(z)), .002+1.e-17)
            times = [t+row["offset_s"]+.006*x+(t-.006)*y for t in (.0065, .0145)]
            np.testing.assert_allclose(times, row["samples_s"], rtol=0., atol=1e-17)
            self.assertLess(abs(row["witness_rad"]-row["modal_rad"]), 1e-13)

    def test_invalid(self):
        for kw in (dict(ppm=0), dict(offset_s=.01), dict(ppm=1e6)):
            with self.assertRaises(ValueError):
                bound([0., .03], lambda t: -t, **kw)
