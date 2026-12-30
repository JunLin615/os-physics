from fractions import Fraction as Q
import unittest

import numpy as np
from numpy.polynomial.legendre import legvander

from benchmarks.guide_panels import kinematic, operators, restriction, static, study


class Panels(unittest.TestCase):
    def test_change_of_variable(self):
        x = np.linspace(-1, 1, 11)
        for center in (Q(-1, 2), Q(1, 2)):
            r = restriction(9, center, Q(1, 2))
            np.testing.assert_allclose(legvander(x, 8) @ r.astype(float),
                                       legvander(float(center)+x/2, 8), atol=1e-14)

    def test_air_equilibrium(self):
        p = 5
        w = Q(1, 3)
        d = operators(p)[0]
        xx, yy, xy = static(p, w, np.arange(16).reshape(4, 4))
        self.assertFalse((d @ xx+2/w*xy @ d.T).any())
        self.assertFalse((d @ xy+2/w*yy @ d.T).any())
        minus = [(-1)**i for i in range(p+3)]
        self.assertFalse((minus @ xy).any())
        for t in yy, xy:
            self.assertFalse((t @ minus).any())
            self.assertFalse(t.sum(axis=1).any())

    def test_seam_displacement(self):
        p = 4
        w = Q(1, 2)
        data = np.arange(12).reshape(4, 3)
        (xx, yy, xy), trace = kinematic(p, w, data, -data)
        d, a = operators(p)
        # Recover u and v from normal strains using their known anchors.
        u = a[:p+1, :p+1] @ xx
        v = w/2*yy @ a[:p+1, :p+1].T
        minus = [(-1)**i for i in range(p+1)]
        self.assertFalse((minus @ u).any())
        self.assertFalse(v.sum(axis=0).any())
        for component in u, v:
            self.assertFalse((component @ minus).any())
            self.assertFalse(component.sum(axis=1).any())
        self.assertFalse((trace-u.sum(axis=0)).any())
        d = d[:p+1, :p+1]
        self.assertFalse((xy-u @ d.T/w-d @ v/2).any())

    def test_contacts(self):
        tangent, ramp, a, b = study(3, 4)["cases"]
        self.assertEqual(tangent["combined_N"][0][0], 0)
        self.assertEqual(a["combined_N"], b["combined_N"][::-1])
        for case in ramp, a:
            left, right = case["old_N"][0]
            lo, hi = case["combined_N"][0]
            self.assertTrue(left <= lo <= hi <= right)

    def test_uneven_panels(self):
        for cuts in ((0,), (1,), (.5, .5), (.7, .3)):
            with self.assertRaises(ValueError):
                study(2, cuts=cuts)
        report = study(3, 4, cuts=["3/8", "5/8"])
        self.assertEqual(report["cuts"], [Q(3, 8), Q(5, 8)])
        tangent, ramp, a, b = report["cases"]
        self.assertEqual(tangent["patch_N"][0][0], 0)
        self.assertEqual(a["patch_N"], b["patch_N"][::-1])
        for case in (ramp, a):
            left, right = case["combined_N"][0]
            self.assertLess(left, right)
