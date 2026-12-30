import unittest

import numpy as np

from benchmarks.feedback_solid_paired_starts import starts, study


class PairedStarts(unittest.TestCase):
    def test_coverage_and_reflection(self):
        swap = np.array([0, 2, 1, 3])
        fields = np.asarray(list(starts(4, np.array([1, 2]), swap, 7, 3., 10., 41)))
        np.testing.assert_array_equal(fields[::2, swap], fields[1::2])
        for i in (1, 2):
            np.testing.assert_array_equal(np.sort(np.floor(fields[::2, i]-303)), np.arange(7))
        with self.assertRaises(ValueError):
            list(starts(4, [1, 2], swap, 3, 5., 61., 41))

    def test_reflected_solution(self):
        result = study(n=4, depth=4, watts=3.1, count=1, low=6., high=7.)
        first, second = result["trials"]
        self.assertEqual(first["candidate"], second["candidate"])
        self.assertLess(first["paired_gap_K"], result["separation_K"])
        self.assertEqual(result["candidates"][0]["partners"], [0])
