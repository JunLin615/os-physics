import unittest

import numpy as np

from benchmarks.shoe_strip_pair import compare
from os_physics.contact_front import pair_exposure


class StripPair(unittest.TestCase):
    def test_two_sample_union(self):
        # Unit right triangle. Offset magnitudes x, then y. p=x+y.
        nodes = np.array([[0., 0.], [1., 0.], [0., 1.]])
        paths = [nodes*[1., 0.], nodes*[0., 1.]]
        result = pair_exposure(nodes, [[0, 1, 2]], [0., 1., 1.], paths, .5, 64)
        # Safe square [0,1/2]^2. Its area is 1/4 and pressure integral 1/8.
        for key, exact in (("exposed_m2", .25), ("exposed_N", 1/3-1/8)):
            lo, hi = result[key]
            self.assertAlmostEqual(lo, exact, delta=1e-14)
            self.assertLessEqual(hi-exact, .001)
            self.assertGreater(hi, lo)

    def test_whole_patch_violation_preserved(self):
        baseline = compare(0.)
        self.assertTrue(baseline["exceeded"])
        self.assertLess(baseline["closed_peak"]["offset_m"], 3.05e-6)
        self.assertEqual(baseline["exposed_N"], [0., 0.])
        coarse, fine = compare(.2e-6), compare(.2e-6, 128)
        self.assertEqual(fine["closed_peak"]["step"], 0)
        self.assertGreater(fine["exposed_N"][0], .28)
        self.assertLess(fine["exposed_N"][1], coarse["exposed_N"][1])

    def test_open(self):
        r = pair_exposure([[0., 0.], [1., 0.], [0., 1.]], [[0, 1, 2]], [0.]*3,
                          np.ones((1, 3, 2)), 1.)
        self.assertIsNone(r["closed_peak"])
        self.assertTrue(r["exceeded"])
        self.assertEqual(r["exposed_N"], [0., 0.])
