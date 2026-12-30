import unittest

import numpy as np

from benchmarks.base_probe_cross_margin import allowance, study
from benchmarks.base_probe_cross_clock import study as sampled


class AreaMargins(unittest.TestCase):
    def test_quartic_remainder(self):
        nodes = np.array([-1., -.5, 0., 1.])
        radius = .43
        values = np.linspace(-radius, radius, 101)
        # The quartic vanishes at every interpolation node.
        bound, error = allowance(nodes, np.zeros(4), 24., radius)
        self.assertEqual(bound, error)
        self.assertGreaterEqual(bound, max(abs(np.prod(values[:, None]-nodes, axis=1))))

    def test_independent_edges(self):
        result = study([500], low=2, high=3, count=9, limit=0.)
        row = result["rows"][0]
        self.assertTrue(row["robust_failure"])
        self.assertGreater(row["interpolation_m_s"], 0)
        direct = sampled([-.5, .5], low=2, high=3, count=9)
        self.assertAlmostEqual(row["both_early_norm_m"], direct["rows"][0]["norm_m"], places=16)
        for point in direct["rows"]:
            a, b = point["window_s"]
            self.assertLess(row["margin_lower_m_s"], (b-a)*point["norm_m"])
        with self.assertRaises(ValueError):
            study([1001], low=2, high=3, count=9)
