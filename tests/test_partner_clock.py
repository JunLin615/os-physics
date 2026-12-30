import unittest

import numpy as np

from benchmarks.shoe_partner_clock import CAP, H, L, T, YIELD, clock, compare


class Clock(unittest.TestCase):
    def test_mass_and_startup(self):
        # The sheet's free zero mode at this stroke stays in overlap
        # to floating accuracy. Its midpoint integral is exact for each
        # constant source bin, including the half-intensity ramp.
        d = .002
        r = YIELD*T/d
        expected = H/1e3*CAP*L*YIELD*d/T*(.5*r*(T-1.5*r)+.5*(T-2*r)**2)
        for n in (1, 3, 32):
            row = clock(share=0., bins=n)
            np.testing.assert_allclose(row["free_by_body_J"][1], expected, rtol=1e-13)
            self.assertLess(row["shoe_out_J"][1], 0.)
            self.assertGreater(row["shoe_out_J"][0], -expected)
            self.assertLess(row["contraction"], .13)

    def test_separate_contrasts(self):
        row = compare(bins=4, panels=64, count=8, splits=16)
        self.assertGreater(row["continuous_minus_clock_J"][0], 0.)
        np.testing.assert_allclose(np.array(row["clock_minus_finite_J"])+row["finite_J"],
                                   row["shoe_out_J"])
        np.testing.assert_allclose(np.array(row["continuous_minus_clock_J"])
                                   +row["shoe_out_J"][::-1], row["continuous_J"])

    def test_extreme_strokes(self):
        for d in (3*YIELD, .002, L):
            lo, hi = clock(d, bins=8, splits=1)["shoe_out_J"]
            a, b = clock(d, bins=8, splits=16)["shoe_out_J"]
            self.assertLessEqual(lo, a)
            self.assertLess(a, b)
            self.assertLessEqual(b, hi)
        for bad in (dict(splits=False), dict(distance=np.inf), dict(bins=0), dict(share=-1.)):
            with self.assertRaises(ValueError):
                clock(**bad)
