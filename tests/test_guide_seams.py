from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_panels import operators, restriction, study
from benchmarks.guide_seams import shared_designs, shared_fields, restrict_design


class Coupled(unittest.TestCase):
    def test_restricted_fields(self):
        # Nonzero normal and shear tractions must pass through the cut.
        p = 5
        u = np.arange(15).reshape(p, 3)
        v = 1-u
        bubbles = np.arange(8).reshape(p-1, 2)
        (strain, end), dual = shared_fields(p, u, v, bubbles)
        designs = shared_designs(p, 2)
        seam = []
        for center, width, sign in ((Q(-2, 3), Q(1, 3), 1), (Q(1, 3), Q(2, 3), -1)):
            r = restriction(p+3, center, width)
            d, a = operators(p)
            xx, yy, xy = [x @ r.T for x in dual]
            self.assertFalse((d @ xx+2/width*xy @ d.T).any())
            self.assertFalse((d @ xy+2/width*yy @ d.T).any())
            at = np.array([sign**i for i in range(p+3)])
            short = r[:p+1, :p+1]
            displacement = a[:p+1, :p] @ u @ short[:, :3].T
            right = a[:p+1, :p].copy()
            right[0, 0] -= 1
            transverse = right @ v @ short[:, :3].T
            seam.append([yy @ at, xy @ at, displacement @ at[:-2], transverse @ at[:-2]])
            xx[0] = 0
            for design, coeff, fields, trace in (
                    (designs[0], np.r_[u.ravel(), v.ravel()],
                     [x @ short.T for x in strain], short @ end),
                    (designs[1], bubbles.ravel(), (xx, yy, xy), -xx.sum(axis=0)[:p+1])):
                matrix, change = restrict_design(design, r)
                expected = np.asarray(fields, float)
                expected[2] *= np.sqrt(2.)
                np.testing.assert_allclose(matrix @ coeff, expected.ravel(), atol=1e-13)
                np.testing.assert_allclose(change @ coeff, np.asarray(trace, float), atol=1e-13)
        for left, right in zip(*seam):
            self.assertTrue(left.any())
            np.testing.assert_array_equal(left, right)

    def test_shared_bounds(self):
        with self.assertRaises(ValueError):
            study(3, 4, [Q(1, 3), Q(2, 3)], shared=True)
        tangent, ramp, a, b = study(3, 4, shared=True)["cases"]
        self.assertEqual(tangent["combined_N"][0][0], 0)
        self.assertEqual(a["combined_N"], b["combined_N"][::-1])
        for case in (a, ramp):
            self.assertGreater(case["twice_gap"], 0)
            self.assertLess(*case["combined_N"][0])
