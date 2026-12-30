import unittest

import numpy as np

from os_physics.contact_partner import normal


class Loaded(unittest.TestCase):
    def setUp(self):
        self.yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        self.faces = [[0, 1, 2]]
        self.a = np.column_stack((self.yz[:, 0], self.yz))
        self.b = np.column_stack((np.zeros(3), self.yz))

    def run_case(self, ref, limit, depth=12):
        return normal(self.yz, self.faces, self.a, self.faces, self.b, 6.,
                      platen_reference_yz_m=ref, pair_limit_m=limit, pair_depth=depth)

    def test_rank_one(self):
        # Pressure 6y on y+z <= 1. Material separation y > 1/2.
        prior = np.inf
        for d in (0, 4, 12):
            r = self.run_case(self.yz*[2., 1.], .5, d)
            self.assertAlmostEqual(r["compression_N"], 1.)
            q = r["loaded_offset"]
            self.assertEqual(q["supremum_m"], 1.)
            for key, expected in (("above_m2", .125), ("above_N", .5)):
                a, b = q[key]
                self.assertLessEqual(a, expected)
                self.assertGreaterEqual(b, expected)
            self.assertLessEqual(b-a, prior)
            prior = b-a
        self.assertLess(prior, .05)

    def test_radial(self):
        # A quarter disk remains below the threshold.
        r = self.run_case(2*self.yz, .5, 14)["loaded_offset"]
        for key, expected in (("above_m2", .5-np.pi/16), ("above_N", .75)):
            a, b = r[key]
            self.assertLessEqual(a, expected)
            self.assertGreaterEqual(b, expected)
            self.assertLess(b-a, .03)

    def test_detached_and_invalid(self):
        self.a[:, 0] = -1.
        r = self.run_case(self.yz, .1)["loaded_offset"]
        self.assertIsNone(r["supremum_m"])
        self.assertEqual(r["above_N"], [0., 0.])
        with self.assertRaises(ValueError):
            self.run_case(None, .1)
