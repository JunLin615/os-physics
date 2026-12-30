import unittest

import numpy as np

from benchmarks.layer_stress import study


class LayerStress(unittest.TestCase):
    def test_axial_gradient(self):
        cold = study(False)
        self.assertEqual(len(cold["points"]), 48)
        for row in cold["points"].values():
            axial = 350e6*row["point_m"][0]
            np.testing.assert_allclose(row["stress_Pa"], [axial, 0, 0, 0, 0, 0],
                                       rtol=0, atol=1e-6)
        expected = cold["analytic_volume_m3"]
        self.assertAlmostEqual(sum(expected), 2e-7, delta=1e-20)
        for volume in cold["volumes_m3"].values():
            for side in zip(*volume):
                np.testing.assert_allclose(side, expected, rtol=0, atol=1e-19)

    def test_heated_interface(self):
        hot = study(True)
        rows = [r for r in hot["points"].values() if r["point_m"] == [.01, 0., 0.]]
        self.assertEqual({r["rise_K"] for r in rows}, {16.})
        self.assertGreater(np.ptp([r["von_mises_Pa"] for r in rows]), 1e5)
        for volume in hot["volumes_m3"].values():
            for low, high in volume:
                self.assertTrue(0 <= low <= high <= 1e-6/6+1e-20)
