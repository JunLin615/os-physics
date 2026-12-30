import unittest

import numpy as np
from scipy.special import ndtr

from benchmarks.shoe_partner_continuous import D, L, T, YIELD, continuous, retained


class ContinuousStrip(unittest.TestCase):
    def test_image_sum(self):
        # Compare the interval formulas with a sum over reflected copies
        # of each observation interval, including strokes near either end.
        for d in (3*YIELD, .002, L):
            v = d/T
            for start in (1.5*YIELD/v, .8*T):
                lag = np.geomspace(1e-10, T-start, 19)
                u = d-v*(start+lag)
                lo, hi, sheet = retained(d, v, .99*lag, 1.01*lag,
                                         start+.99*lag, start+1.01*lag)
                for r in (YIELD, min(2*YIELD, v*start)):
                    for x, left, right, lower, upper in (
                            (d-v*start+r, u, L, lo, hi), (r, 0., L-u, sheet, 1.)):
                        mass = 0.
                        for i in range(-2, 3):
                            for sign in (-1, 1):
                                mean = sign*x+2*i*L
                                mass += (ndtr((right-mean)/np.sqrt(2*D*lag))
                                         - ndtr((left-mean)/np.sqrt(2*D*lag)))
                        self.assertTrue(np.all(mass >= lower-1e-11))
                        self.assertTrue(np.all(mass <= upper+1e-11))

    def test_refine_and_conserve(self):
        coarse = continuous(panels=64)
        fine = continuous(panels=256)
        self.assertAlmostEqual(fine["work_J"], 7.9988e-7, delta=1e-20)
        self.assertTrue(fine["excludes_zero"])
        lo, hi = fine["shoe_out_J"]
        self.assertGreater(lo, 45.8e-9)
        self.assertLess(hi, 47.9e-9)
        self.assertGreater(lo, coarse["shoe_out_J"][0])
        self.assertLess(hi, coarse["shoe_out_J"][1])
        self.assertLess(lo, hi)

    def test_share_and_cases(self):
        a = continuous(share=0., panels=32)
        b = continuous(share=1., panels=32)
        self.assertLess(a["shoe_out_J"][1], 0.)
        self.assertGreater(b["shoe_out_J"][0], 0.)
        mid = continuous(share=.5, panels=32)
        np.testing.assert_allclose(mid["shoe_out_J"], np.mean(
            [a["shoe_out_J"], b["shoe_out_J"]], axis=0))
        self.assertFalse(continuous(panels=1)["excludes_zero"])
        for bad in (dict(panels=True), dict(distance=2*YIELD), dict(share=np.nan)):
            with self.assertRaises(ValueError):
                continuous(**bad)
