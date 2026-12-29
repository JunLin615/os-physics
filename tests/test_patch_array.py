import json
from copy import deepcopy
from pathlib import Path
import unittest

import numpy as np

from os_physics.patch_motion import array_history


class Array(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("studies/patch_array.json").read_text())
        self.side = self.case["sensors"]["side"]

    def test_rigid(self):
        row = array_history(**self.case)["sensors"]["side"]
        np.testing.assert_allclose(row["relative"]["mean_m"], [1e-9, 0, -1.5e-9], atol=1e-23)
        np.testing.assert_allclose(row["relative"]["mean_rad"], [0, 1.5e-9, 0], atol=1e-23)
        for v in row["simultaneous"].values():
            np.testing.assert_allclose(v, 0, atol=1e-23)
        self.assertAlmostEqual(row["sampling"][1]["worst_mean_error"], 1.)

    def test_partial(self):
        bad = self.case["sensors"]["edge"] = deepcopy(self.side)
        bad["patch"]["nodes_m"][1][1] = 2
        rows = array_history(**self.case)["sensors"]
        self.assertIsNone(rows["edge"]["relative"])
        self.assertAlmostEqual(rows["edge"]["covered_fraction"][0], .5)
        self.assertIsNotNone(rows["side"]["relative"])

    def test_time_range(self):
        self.side.update(times_s=[1, 2], window_s=[1, 2])
        row = array_history(**self.case)["sensors"]["side"]
        self.assertIsNone(row["simultaneous"])
        self.assertIsNotNone(row["relative"])
        self.side["window_s"] = [0, 2]
        with self.assertRaises(ValueError):
            array_history(**self.case)
