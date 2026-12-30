import unittest

import numpy as np

from benchmarks.shoe_partner_cosine import CAP, L, YIELD, project, study


class Cosine(unittest.TestCase):
    def test_integrated_jump(self):
        nodes, weights = np.polynomial.legendre.leggauss(32)
        count = 6
        freq = np.arange(count)*np.pi/L
        norm = np.r_[1., np.full(count-1, np.sqrt(2.))]
        for u in (0., .001, .0019997, .002):
            g, q = project(count, u, .002)
            def pair(y):
                a = norm*np.cos(y[:, None]*freq)
                b = norm*np.cos((y[:, None]-u)*freq)
                return a, b
            a, b = pair(u+(L-u)*(1+nodes)/2)
            jump = np.column_stack((a, -b))
            numeric = (jump.T*weights) @ jump*(1e4*(L-u)/(2*L))
            np.testing.assert_allclose(g, numeric, atol=5e-11, rtol=0.)
            left = u+YIELD
            width = max(0., min(.002, u+2*YIELD)-left)
            a, b = pair(left+width*(1+nodes)/2)
            expect = weights @ np.column_stack((a, b))*(CAP*width/(2*L))
            np.testing.assert_allclose(q, expect, atol=5e-11, rtol=0.)

    def test_sheet_storage(self):
        for n in (1, 8):
            for share in (0., .5, 1.):
                result = study(count=n, bins=16, share=share)["reset_minus_carried"]
                self.assertAlmostEqual(result["work_J"], 7.9988e-7, delta=1e-19)
                self.assertLess(result["exchange_defect_J"], 1e-20)
                stored = 1000*L**2*result["end_modal_K"][n]
                self.assertAlmostEqual(stored, (1-share)*result["work_J"]+result["shoe_out_J"],
                                       delta=1e-19)
                if share in (0., 1.):
                    self.assertGreater((2*share-1)*result["shoe_out_J"], 0.)

    def test_require_full_width_interval(self):
        for bad in (dict(count=True), dict(bins=0), dict(distance=2*YIELD), dict(share=2.)):
            with self.assertRaises(ValueError):
                study(**bad)
