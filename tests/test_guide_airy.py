from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_airy import certify, operators, positive, strains, stress, study


class Airy(unittest.TestCase):
    def test_equilibrium(self):
        p = 5
        d, _ = operators(p)
        xx, yy, xy = stress(p, [Q(1)]*(p+1), np.arange(16).reshape(4, 4))
        self.assertFalse((d @ xx+2*xy @ d.T).any())
        self.assertFalse((d @ xy+2*yy @ d.T).any())
        minus = [(-1)**i for i in range(p+3)]
        self.assertFalse((minus @ xy).any())
        for t in (yy, xy):
            self.assertFalse((t @ minus).any())
            self.assertFalse(t.sum(axis=1).any())

    def test_exact_extension(self):
        # u=2X, external stress 3, internal stress 2, end pressure 1.
        trial = np.zeros((3, 3, 2))
        trial[1, 0, 0] = 1
        strain, end = strains(trial)
        dual = stress(2, [Q(2), Q(), Q()], [[Q()]])
        report = certify(strain, end, dual, 3, 0, 3)
        self.assertEqual(report["radius_N"], 0)
        self.assertEqual(report["reactions_N"], [[Q(1, 2)]*2, [0, 0]])

    def test_crossing(self):
        self.assertEqual(positive([Q(), Q(1), Q()], 1), (Q(1, 4), Q(1, 4), Q(1, 6)))

    def test_reversal(self):
        tangent, ramp, a, b = study(2, 5)["cases"]
        self.assertLess(tangent["radius_N"], 1e-6)
        self.assertEqual(tangent["reactions_N"][0][0], 0)
        self.assertEqual(a["reactions_N"], b["reactions_N"][::-1])
        for case, estimate in ((ramp, .06245551), (a, .86047411)):
            lo, hi = case["reactions_N"][0]
            self.assertTrue(lo < estimate < hi)

    def test_unknown_constant_stress(self):
        # The free correction recovers the exact stress even if the
        # trial uniform axial stress and pressure were quite wrong.
        trial = np.zeros((3, 3, 2))
        trial[1, 0, 0] = 1
        strain, end = strains(trial)
        dual = stress(2, [Q(7), Q(), Q()], [[Q()]])
        report = certify(strain, end, dual, 3, 0, 0)
        self.assertGreater(report["radius_N"], 1)
        self.assertEqual(report["optimized"]["radius_N"], 0)
        self.assertEqual(report["intersection_N"], [[Q(1, 2)]*2, [0, 0]])

    def test_unresolved_leaf(self):
        coeff = [Q(), Q(1), Q()]
        self.assertLess(positive(coeff, 0, underestimate=True)[2], Q(1, 6))
        self.assertGreater(positive(coeff, 0)[2], Q(1, 6))

    def test_front_union(self):
        from benchmarks.guide_airy import support
        row = [Q(-1), Q(1)]
        self.assertEqual(support(row, 0), 1)
        self.assertEqual(support(row, 3), Q(1, 2))
        self.assertEqual(support(row, 3, row[::-1]), 1)
        self.assertEqual(support(row, 3, row), Q(1, 2))

    def test_local_uniform(self):
        # Deliberately cross the exact activation threshold in the trial.
        for value in (0, .5, 1, 1.5, 2, 4):
            trial = np.zeros((3, 3, 2))
            trial[1, 0, 0] = value/2
            strain, end = strains(trial)
            dual = stress(2, [Q(2), Q(), Q()], [[Q()]])
            for bias in range(-4, 5):
                result = certify(strain, end, dual, bias, 0, 3)
                for sign, (lo, hi) in zip((1, -1), result["combined_N"]):
                    self.assertTrue(lo <= max(0, sign*bias-1)/4 <= hi)

    def test_local_reversal(self):
        tangent, ramp, a, b = study(3, 4)["cases"]
        self.assertEqual(tangent["combined_N"][0][0], 0)
        self.assertEqual(a["combined_N"], b["combined_N"][::-1])
        self.assertEqual(*a["combined_N"])
        for case in (a, ramp):
            lo, hi = case["combined_N"][0]
            left, right = case["intersection_N"][0]
            self.assertLess(hi-lo, right-left)
