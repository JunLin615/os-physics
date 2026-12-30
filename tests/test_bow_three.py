"""Symmetric support sensors retain the static normalization during a switch."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.bow_patches import sensor
from benchmarks.bow_three import assembly, compare


class Three(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(degree=3, patches_m=[.0004, .0002, .0002])

    def test_endpoint_trials(self):
        for patch in ([.0004, .0002, .0002], [.00015, .0003, .001]):
            data = compare(dict(self.case, patches_m=patch), [(1, 3)])
            row, = data["results"]
            for key in ("initial_minus_trial_rad", "final_minus_trial_rad"):
                self.assertLess(abs(row[key]), 1e-15)

    def test_outer_pair_normalization(self):
        for n, p in [(1, 4), (2, 2), (2, 3)]:
            *_, row = assembly(self.case, 6, 4, n=n, p=p)
            pair = sensor(n, p, .001, .0004, .0002)
            np.testing.assert_allclose(row[-len(pair):], .8*pair, rtol=0, atol=1e-11)
            self.assertFalse(row[:-len(pair)].any())

    def test_outside(self):
        with self.assertRaises(ValueError):
            compare(dict(self.case, history={}), [(1, 3)])
        with self.assertRaises(ValueError):
            assembly(dict(self.case, patches_m=[.0004, .0003, .0001]), 6, 4, n=2, p=2)
