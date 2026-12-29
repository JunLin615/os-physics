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

    def test_multiple_starts(self):
        study = case(3.)
        # Deliberately contradict the training loads in the holdout.
        study["experiments"][2]["observations"][0]["value"] = 0.
        result = solve(**study,additional_starts=[dict(clearance=1.1e-6)])
        self.assertEqual(result["selected_start"],1)
        self.assertEqual([row["rank"] for row in result["starts"]],[0,2])
        self.assertGreater(result["holdout_chi_square"],1000)
        np.testing.assert_allclose(result["estimates"],[1e-6,5e12],rtol=1e-8)
        for bad in ([],[{}],[dict(clearance=-1)],[dict(other=2)]):
            with self.assertRaises(ValueError):
                solve(**study,additional_starts=bad)

    def test_outside_table(self):
        from benchmarks.coupon_fit import case as coupon
        study = coupon()
        study["initial"]["mount"] = 150.
        result = solve(**study,additional_starts=[dict(mount=96.)])
        self.assertEqual(result["starts"][0]["status"],"unresolved")
        self.assertEqual(result["selected_start"],1)
        self.assertAlmostEqual(result["estimates"][0],94.98404,places=4)
