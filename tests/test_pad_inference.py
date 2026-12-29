import unittest

import numpy as np

from benchmarks.pad_inference import case
from os_physics.identify import solve


class OffsetFit(unittest.TestCase):
    def test_holdout(self):
        r = solve(**case())
        np.testing.assert_allclose(r["estimates"], [-4e-7,5e12], rtol=1e-8)
        self.assertEqual(r["fit_coordinates"], ["µm","log"])
        self.assertEqual(r["units"], ["m","N/m³"])
        self.assertLess(r["holdout_chi_square"], 1e-10)
        # Linear extrapolation from +6,+10 to -6 has weights 4,-3.
        self.assertAlmostEqual(r["holdout"][1]["parameter_std"], 5., places=5)
        self.assertAlmostEqual(r["holdout"][1]["prediction_std"], np.sqrt(26), places=5)

    def test_one_temperature(self):
        r = solve(**case(single=True))
        self.assertEqual(r["rank"], 1)
        self.assertIsNone(r["covariance"])
        self.assertGreater(r["holdout"][-1]["unresolved_mixed_sensitivity"], 0.)
