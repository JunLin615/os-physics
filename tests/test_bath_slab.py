import unittest

import numpy as np

from benchmarks.bath_slab import measure, reference, slab


class SlabTests(unittest.TestCase):
    def test_series_and_reactions(self):
        exact = reference()
        np.testing.assert_allclose(list(reference(3).values()), list(exact.values()), rtol=1e-12)
        self.assertAlmostEqual(exact["surface_K"], 304.12399671)
        for mirror in (False, True):
            values = measure(slab(8,64,mirror))
            self.assertLess(abs(values["surface_K"]-exact["surface_K"]), .005)
            self.assertLess(abs(values["bottom_m"]-exact["bottom_m"]), 1.3e-10)
            self.assertAlmostEqual(values["bottom_m"]*2e12 + values["top_m"]*5e12, 0, places=5)
            self.assertAlmostEqual(values["mean_rise_K"]/exact["mean_rise_K"],
                                   values["bottom_m"]/exact["bottom_m"], places=10)

    def test_cancelled_errors(self):
        exact = reference()["surface_K"]
        coarse = measure(slab(2,8))["surface_K"]-exact
        refined_time = measure(slab(2,64))["surface_K"]-exact
        self.assertGreater(refined_time, 5*coarse)
        self.assertGreater(coarse, 0)
