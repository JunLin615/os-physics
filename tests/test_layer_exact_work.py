from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_exact_work import SHAPE, integrated, study
from benchmarks.layer_work_bounds import study as numerical


class ExactWork(unittest.TestCase):
    def test_mixed_monomials(self):
        stress = np.zeros((6, 2, *SHAPE), object)
        stress[0, 0, 1, 2, 1] = Q(3, 5)
        stress[2, 1, 3, 6, 6] = Q(2, 7)
        stress[4, 1, 1, 0, 2] = Q(11, 3)
        a = integrated(stress, 10, Q(1, 4))
        volume = Q(1, 300*200**2)
        self.assertEqual(a[0, 1], -volume*Q(1, 4)*Q(3, 5)*Q(2, 7)/(5*9*8*10))
        self.assertEqual(a[1, 1], volume*(Q(2, 7)**2/(7*13*13)
                                         + Q(5, 2)*Q(11, 3)**2/(3*5))/10)

    def test_analytic_zero(self):
        report = study(False)
        lo, hi = report["limits_N"]
        self.assertTrue(-1e-9 < lo <= 0 <= hi < 1e-9)

    def test_exact_negative(self):
        report = study(True)
        center = Q(report["center_N"])
        square = Q(report["radius_squared_N2"])
        lo, hi = map(Q, report["limits_N"])
        self.assertTrue(lo < center < hi < 0)
        self.assertGreaterEqual(min((center-lo)**2, (center-hi)**2), square)
        other = numerical(6, 2, True)["all_planes"]
        np.testing.assert_allclose(report["limits_N"], other["limits_N"], atol=1e-7, rtol=0.)

    def test_smooth_corner(self):
        report = study(True, corner=True)
        self.assertEqual(Q(report["effective_area_m2"]), Q(1, 1440000))
        lo, hi = map(Q, report["weighted_xx_Pa"])
        self.assertTrue(lo < hi < 0)
        center = Q(report["center_N"])
        square = Q(report["radius_squared_N2"])
        self.assertLess(lo/1440000, center)
        self.assertGreater(hi/1440000, center)
        self.assertGreaterEqual(min((limit/1440000-center)**2 for limit in (lo, hi)), square)
        other = numerical(6, 4, True, corner=True)["all_planes"]
        np.testing.assert_allclose(report["limits_N"], other["limits_N"], atol=1e-7, rtol=0.)
