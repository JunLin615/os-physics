import unittest

import numpy as np

from benchmarks.patch_drift import study
from os_physics.patch_motion import placement_study


class Drift(unittest.TestCase):
    def test_middle_knot(self):
        rows = placement_study(**study())
        self.assertAlmostEqual(rows["nominal"]["projections"]["opening"]["mean_m"]*1e9, 3)
        p = rows["drift"]["projections"]["opening"]
        np.testing.assert_allclose(p["times_s"], [.5, .875, 1])
        np.testing.assert_allclose(np.array(p["displacement_m"])*1e9, [2, 3, 4])
        self.assertAlmostEqual(p["mean_m"]*1e9, 2.75)
        self.assertAlmostEqual(p["temporal_std_m"]**2*1e18, 1/3-1/16)

    def test_invalid_maps(self):
        for pairs in ([[.5,.5],[1,.4]], [[.5,0],[.5,1]], [[.6,0],[1,1]], []):
            data = study()
            data["scenarios"]["drift"]["sensors"]["high"]["clock_pairs_s"] = pairs
            with self.assertRaises(ValueError):
                placement_study(**data)
