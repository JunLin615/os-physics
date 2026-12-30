import unittest

import numpy as np

from benchmarks.shoe_strip_roundtrip import compare
from os_physics.mesh import restriction


class RoundTrip(unittest.TestCase):
    def test_capacity(self):
        cap = np.arange(1., 28.)
        R, coarse = restriction([1, 1, 1], 2, cap)
        np.testing.assert_allclose(R @ np.ones(27), 1.)
        np.testing.assert_allclose(R.T @ coarse, cap)
        self.assertGreater(R.data.min(), 0.)
        for mass in (cap[1:], -cap):
            with self.assertRaises(ValueError):
                restriction([1, 1, 1], 2, mass)

    def test_no_compression(self):
        r = compare(1, 1, bins=2, fixed=True)
        self.assertLess(abs(r["coarse_defect_J"]), 1e-18)
        for x in r["gate"]["exposure_change_K"].values():
            self.assertLess(abs(x), 1e-18)

    def test_affine_contact(self):
        r = compare(bins=2, fixed=True)
        delta = r["gate"]["exposure_change_K"]
        self.assertLess(abs(delta["mechanical"]), 1e-16)
        self.assertLess(abs(r["coarse_defect_J"]), 1e-18)
        self.assertLess(delta["thermal"], 0.)
