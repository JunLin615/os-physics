import unittest

import numpy as np

from benchmarks.shoe_partner_common_heat import compare, stripes
from benchmarks.shoe_partner_square import L, YIELD, motion, strip


class Stripes(unittest.TestCase):
    def test_both_axes_and_moments(self):
        row = motion(.002, "reset")[0]
        yz = np.array(row["yz_m"])/L
        for axis in (0, 1):
            rule = list(stripes(row, 3, [.001, .002], axis))
            self.assertEqual(len(rule), 54)
            for _, N, w in rule:
                self.assertGreater(min(N), 0.)
                self.assertGreater(w, 0.)
                self.assertAlmostEqual(sum(N), 1.)
            for i in range(5):
                for j in range(5-i):
                    value = sum(w*y**i*z**j for face, N, w in rule
                                for y, z in [N @ yz[face]])
                    self.assertAlmostEqual(value/L**2, 1/((1+i)*(1+j)), delta=1e-14)

    def test_swept_strip(self):
        d = .002
        result = compare({"fixed": motion(d, "reset")}, bins=1, contrast=True,
                         strip_order=1, cuts_m=[YIELD, 2*YIELD, d])
        row = result["cases"]["fixed"]["reset_minus_carried"]
        self.assertAlmostEqual(row["returned_m2"], d*L, delta=1e-17)
        work = (strip(d, 0., d, True, True)-strip(d, 0., d, True, False))[0].sum()
        self.assertAlmostEqual(row["work_J"], work, delta=1e-16)

    def test_bad_rules(self):
        rows = motion(.002, "reset")
        for bad in (dict(cuts_m=[.001]), dict(strip_order=True), dict(strip_order=1, axis=2),
                    dict(strip_order=1, rule="case"), dict(strip_order=1, cuts_m=[.01])):
            with self.assertRaises(ValueError):
                compare({"case": rows}, **bad)
