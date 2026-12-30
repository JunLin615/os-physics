import unittest

import numpy as np

from benchmarks.feedback_solid_split import split


class SplitFilm(unittest.TestCase):
    def test_two_high_starts_between_samples(self):
        result = split(6, 128, np.arange(1., 18.5, .5), 4.003)
        self.assertEqual(result["candidates"], [])
        interval, = result["split_intervals"]
        self.assertEqual(interval["bracket_K"], [317.5, 318.])
        left, right = interval["candidates"]
        self.assertLess(left["mean_K"], interval["turn_K"])
        self.assertGreater(right["mean_K"], interval["turn_K"])
        for state in (left, right):
            self.assertLess(state["max_difference_K"], 1e-6)
            self.assertLess(state["fixed_residual_K"], 1e-8)
