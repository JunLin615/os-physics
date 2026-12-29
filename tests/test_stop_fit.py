from unittest import TestCase

import numpy as np

from benchmarks.stop_fit import case
from os_physics.identify import solve


class StopFit(TestCase):
    def test_recover(self):
        result = solve(**case())
        self.assertEqual(result["rank"],2)
        np.testing.assert_allclose(result["estimates"],[1e-6,5e12],rtol=1e-8)
        # Signed forces F = (g - q)/(C + 1/(k A)), independent 1 N errors.
        compliance = .36/3.5e8+1/5e8
        J = np.array([[1/compliance,(1e-6-.24e-6*t)/(1e-4*5e12**2*compliance**2)]
                      for t in (6,10)])
        inverse = np.linalg.inv(J)
        np.testing.assert_allclose(result["covariance"],inverse@inverse.T,rtol=1e-6)
        self.assertEqual(result["holdout"][0]["unit"],"N m")
        self.assertLess(result["holdout_chi_square"],1e-10)
        self.assertEqual(result["holdout"][1]["predicted"],0.)

    def test_detached_start(self):
        result = solve(**case(3.))
        self.assertEqual(result["rank"],0)
        self.assertIsNone(result["covariance"])
        self.assertGreater(result["chi_square"],1e5)
