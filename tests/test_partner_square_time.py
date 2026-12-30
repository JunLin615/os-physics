import unittest

import numpy as np

from benchmarks.shoe_partner_square import GAUSS, L, YIELD, motion, study as binned
from benchmarks.shoe_partner_square_time import conductance, study
from benchmarks.shoe_partner_temperature import clipped


class ReturnTime(unittest.TestCase):
    def test_shape_and_overlap(self):
        rows = motion(.002, "reset")
        for u in (0., .001, .005, L):
            G = conductance(u)
            self.assertAlmostEqual(G[:4, :4].sum(), 1e4*L*(L-u))
            np.testing.assert_allclose(G.sum(axis=1), 0., atol=1e-15)
        # Integrating a quadratic jump on a moving polygon can produce
        # quartics in offset. Two Gauss points miss this contribution.
        low = sum(conductance(.002*u) for u in GAUSS)/2
        t, w = np.polynomial.legendre.leggauss(3)
        G = sum(v*conductance(.001*(1+u)) for u, v in zip(t, w))/2
        self.assertGreater(abs(G-low).max(), 1e-6)
        np.testing.assert_allclose(G, .01*clipped(rows, 4), atol=1e-15, rtol=0.)

    def test_loaded_sliver(self):
        d = study()["reset_minus_carried"]
        self.assertAlmostEqual(d["work_J"], 7.9988e-7, delta=1e-19)
        self.assertLess(abs(d["total_defect_J"]), 1e-19)
        self.assertLess(abs(d["shoe_defect_J"]), 1e-19)
        # Check the direction and time averaging of the full two-law solve.
        x = binned(bins=2)["reset_minus_carried"]["shoe_out_J"]
        y = binned(bins=4)["reset_minus_carried"]["shoe_out_J"]
        value = d["shoe_out_J"]
        self.assertLess(x, y)
        self.assertLess(y, value)
        self.assertLess(value, 0.)
        self.assertLess(abs(y-value), .3*abs(x-value))

    def test_short_stroke(self):
        d = study(distance=YIELD/2)["reset_minus_carried"]
        self.assertEqual(d["work_J"], 0.)
        self.assertEqual(d["shoe_out_J"], 0.)
        with self.assertRaises(ValueError):
            study(rtol=0.)

    def test_refine_depth_only(self):
        a = study(depth=1)["reset_minus_carried"]
        b = study(depth=2)["reset_minus_carried"]
        self.assertAlmostEqual(a["work_J"], b["work_J"], delta=1e-19)
        self.assertLess(a["shoe_out_J"], 0.)
        self.assertGreater(b["shoe_out_J"], 0.)
        self.assertLess(abs(b["total_defect_J"]), 1e-19)
        self.assertEqual(len(b["end_K"]), 16)
        for depth in (0, True, 1.5):
            with self.assertRaises(ValueError):
                study(depth=depth)
