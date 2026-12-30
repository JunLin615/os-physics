"""Check separate grids against a step exponential and a one-cell global space."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.bow_grid_ramp import study
from benchmarks.bow_heat_cells import study as step
from os_physics import solve


class GridRamp(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.spec = self.case.pop("switch")

    def test_zero_time(self):
        args = self.case, 2, 2, 3, 1
        run = study(*args, 0., ends_us=(.25,))
        ref = step(*args)
        for mode in ("coupled", "frozen"):
            row, = run[mode]
            self.assertLess(abs(row["balance_J"]), 1e-15)
            self.assertAlmostEqual(row["work_J"], ref[mode]["switch_work_J"], delta=1e-18)
            self.assertAlmostEqual(row["mean_change_rad"],
                                   ref[mode]["windows"][0]["mean_change_rad"], delta=1e-13)

    def test_single_cell(self):
        self.case.update(thickness_m=.0008, degree=3)
        self.spec.update(thermal_degree=3, lateral_degree=2, duration_us=.06,
                         ends_us=[.02, .1])
        expected = solve(dict(self.case, switch=self.spec))["switch"]
        run = study(self.case, 1, 3, 1, 3, .06, ends_us=(.02, .1))
        for mode in ("coupled", "frozen"):
            for a, b in zip(run[mode], expected[mode]["windows"], strict=True):
                for name in ("mean_change_rad", "work_J", "stored_change_J", "dissipation_J"):
                    self.assertAlmostEqual(a[name], b[name], delta=1e-14)
                np.testing.assert_allclose(a["end_delta_K"], b["end_delta_K"], atol=1e-11, rtol=0)

    def test_conflict(self):
        with self.assertRaises(ValueError):
            study(dict(self.case, switch=self.spec), 1, 2, 1, 2, .1)
