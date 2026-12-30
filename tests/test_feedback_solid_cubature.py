from math import factorial
import unittest

import numpy as np

from benchmarks.feedback_solid import rule
from benchmarks.feedback_solid_cubature import compare, sweep


class Cubature(unittest.TestCase):
    def test_simplex_moments(self):
        x, w = rule("symmetric5")
        self.assertTrue((w > 0).all())
        np.testing.assert_allclose(x.sum(axis=1), 1.)
        for a in range(6):
            for b in range(6-a):
                for c in range(6-a-b):
                    exact = 2*factorial(a)*factorial(b)*factorial(c)/factorial(a+b+c+2)
                    self.assertAlmostEqual(w @ np.prod(x**[a, b, c], axis=1), exact, places=14)

    def test_acceptance(self):
        self.assertIn("unresolved", compare(dict(times_s=[0, 1]), dict(times_s=[0, .5, 1])))
        self.assertIn("unresolved", compare(dict(unresolved="lost"), {}))
        row = sweep(blocks=1, duration=1e-6, starts=())
        for key, pair in row["comparisons"].items():
            for r in pair:
                self.assertIn("selection_unresolved", r)
                self.assertEqual(len(r["midpoint_delta_K"]), 5)
        a, b, c = row["comparisons"].values()
        for x, y, z in zip(a, b, c, strict=True):
            np.testing.assert_allclose(np.add(x["midpoint_delta_K"], y["midpoint_delta_K"]),
                                       z["midpoint_delta_K"], atol=1e-13)
