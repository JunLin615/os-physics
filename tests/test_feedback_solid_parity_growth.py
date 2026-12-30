import unittest

import numpy as np

from benchmarks.feedback_solid_parity_growth import growth, release, scan, sectors


class MovingParityGrowth(unittest.TestCase):
    def test_coupled_modes_remain_visible(self):
        even, odd = np.eye(2)[:, :1], np.eye(2)[:, 1:]
        J = np.array([[1., -.5], [.25, -3.]])
        I = np.eye(2)
        result = sectors(even, odd)(J, I, I, lambda v: (J+I) @ v)
        self.assertEqual(result["even"]["real_per_s"], 1.)
        self.assertEqual(result["odd"]["real_per_s"], -3.)
        self.assertEqual(result["even"]["direct_residual_W_K"], .25)
        self.assertEqual(result["odd"]["coupling_W_K"], .5)

    def test_unstable_middle(self):
        source = scan(4, 4, 3, (12., 13.))
        states = release(source, 3.1, skew=0.)["released"]
        candidate, = growth(states, steps=(.0001,))["candidates"]
        rate, = candidate["rates"]
        even, odd = [rate["sectors"][k] for k in ("even", "odd")]
        self.assertGreater(even["real_per_s"], 0.)
        self.assertLess(odd["real_per_s"], 0.)
        self.assertAlmostEqual(rate["real_per_s"], even["real_per_s"], places=5)
        for row in (even, odd):
            self.assertLess(row["coupling_W_K"], 1e-8)
            self.assertLess(row["direct_residual_W_K"], 1e-8)
