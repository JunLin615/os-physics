import unittest

import numpy as np

from benchmarks.shoe_partner_cosine import L, project
from benchmarks.shoe_partner_tail import bound, compare, leakage


class Tail(unittest.TestCase):
    def test_overlap_leakage(self):
        # Use the actual same-body and cross-body products at a displaced
        # edge. Choose signs per row that maximize the finite tail sum.
        count = 80
        for u in (.0001, .0023, .008):
            G = project(count, u, .009)[0]/1e4
            for n in (1, 3, 8, 19):
                tail = 1/np.arange(n, count)
                for a in (0, count):
                    for b in (0, count):
                        row = abs(G[a:a+n, b+n:b+count]) @ tail
                        self.assertTrue(np.all(row <= leakage(n)))

    def test_gain_and_refinement(self):
        small = compare(8, 12)
        large = compare(32, 12)
        delta = abs(large["shoe_out_J"]-small["shoe_out_J"])
        for row in (small, large):
            r = row["spatial_tail"]
            self.assertLess(r["contraction"], .13)
            self.assertGreater(r["radius_J"], delta)
            self.assertAlmostEqual(r["radius_J"],
                                   r["direct_J"]+r["first_exchange_J"]+r["remaining_J"])
        self.assertLess(large["spatial_tail"]["radius_J"], small["spatial_tail"]["radius_J"])

    def test_large_cut_and_inputs(self):
        r = bound(128, .002, .8723134332533325, .00023)
        self.assertLess(r["radius_J"], 26e-9)
        self.assertGreater(r["radius_J"], 25e-9)
        for n, jump in [(False, 0.), (1, -1.), (2, np.inf)]:
            with self.assertRaises(ValueError):
                bound(n, .002, .5, jump)
