import unittest

import numpy as np

from os_physics.polynomial_exposure import exposure


class Exposure(unittest.TestCase):
    def test_two_hidden_passages(self):
        def channels(t):
            return [.01-(t-.25)**2, .04-(t-.65)**2]
        for n in (2, 7):
            row = exposure([0, 1], channels, n, 0., guard=1e-12)
            lo, hi = row["duration_s"]
            self.assertLessEqual(lo, .6)
            self.assertGreaterEqual(hi, .6)
            self.assertLess(hi-lo, 4e-6)

    def test_union_and_contact(self):
        def channels(t):
            return [t-.25, .75-t]
        row = exposure([0, .4, 1], channels, 1, 0.)
        np.testing.assert_allclose(row["duration_s"], [1, 1])
        self.assertEqual(exposure([0, 1], lambda t: [t*0], 7, 0., guard=1e-9)["unresolved_s"], 1)
        row = exposure([0, 1], lambda t: [-(t-.3)**2], 7, 0., guard=1e-12)
        self.assertEqual(row["duration_s"][0], 0)
        self.assertLess(row["unresolved_s"], 5e-6)

    def test_invalid(self):
        for knots, degree in (([0, 0], 1), ([0, 1], 8), ([0, 1], 1)):
            with self.assertRaises(ValueError):
                exposure(knots, lambda t: [np.nan*t], degree, 0.)
