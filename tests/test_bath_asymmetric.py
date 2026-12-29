import unittest

import numpy as np

from benchmarks.bath_asymmetric import case, temperature
from benchmarks.bath_slab import reference
from os_physics.identify import solve


class AsymmetricBathTests(unittest.TestCase):
    def test_step_symmetries(self):
        symmetric = temperature((305.,305.), .025, (24000.,24000.))
        ref = reference(fourier=.25)
        np.testing.assert_allclose(symmetric, [ref["surface_K"]]*2+[300+ref["mean_rise_K"]],
                                   rtol=0, atol=1e-10)
        direct = temperature((298.,308.), .05)
        reflected = temperature((308.,298.), .05, (12000.,24000.), terms=8)
        np.testing.assert_allclose(direct, reflected[[1,0,2]], rtol=0, atol=1e-10)

    def test_missing_gauge_and_load(self):
        limited = solve(**case(1, 4, "bottom"))
        self.assertEqual(limited["rank"], 3)
        self.assertIsNone(limited["covariance"])
        self.assertGreater(limited["holdout"][3]["unresolved_log_sensitivity"], 1e-11)
        for coverage in ("both", "loaded"):
            fit = solve(**case(1, 4, coverage))
            self.assertEqual(fit["rank"], 4)
            np.testing.assert_allclose(fit["estimates"], [24000,12000,2e12,5e12], rtol=1e-6)
            self.assertLess(fit["chi_square"], 1e-10)
            self.assertGreater(fit["holdout_chi_square"], 100)
