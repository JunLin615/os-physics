import unittest

import numpy as np

from benchmarks.feedback_solid_pair_tail import study
from benchmarks.feedback_solid_rebalance import film


class PairTail(unittest.TestCase):
    def test_film_curvature(self):
        T = np.linspace(301., 359., 100)
        _, _, second = film(T, curvature=True)
        numerical = (film(T+.0001)[1]-film(T-.0001)[1])/.0002
        np.testing.assert_allclose(second, numerical, rtol=1e-6, atol=1e-9)

    def test_separation_and_refinement(self):
        coarse = study(8, 1024)
        fine = study(8, 2048)
        self.assertGreater(coarse["mean_gap_K"], .107)
        self.assertGreater(fine["mean_gap_K"], coarse["mean_gap_K"])
        for a, b in zip(coarse["candidates"], fine["candidates"], strict=True):
            low, high = a["mean_interval_K"]
            self.assertLess(low, b["mean_K"])
            self.assertGreater(high, b["mean_K"])
        self.assertIn("unresolved", study(8, 512))
        self.assertIn("unresolved", study(10, 1024))
