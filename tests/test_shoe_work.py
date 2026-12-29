import unittest

import numpy as np

from benchmarks.shoe_work import work, check
from benchmarks.shoe_face import study


class ThermalWork(unittest.TestCase):
    def test_closed_path(self):
        # Same endpoints, a nonzero area in temperature-stress space.
        T = np.array([[300.],[310.],[310.],[300.],[300.]])
        S = np.array([[0.],[0.],[2e6],[2e6],[0.]])
        volume = np.array([1e-6])
        self.assertAlmostEqual(work(T, S, volume), 4e-4)
        self.assertAlmostEqual(work(T[::-1], S[::-1], volume), -4e-4)
        self.assertEqual(work(T[::4], S[::4], volume), 0.)

    def test_contact(self):
        start = study()["trials"][1]["end_K"]
        row = check(start, 1, "consistent", 16)["holds"][-1]
        self.assertAlmostEqual(row["cumulative_work_J"]["fine"], .011474514, places=8)
        self.assertLess(abs(row["imbalance_J"]["fine"]), 1e-9)
        self.assertGreater(abs(row["imbalance_J"]["endpoint"]), 1e-8)
        with self.assertRaises(ValueError):
            check(start, 1, "consistent", 3)
