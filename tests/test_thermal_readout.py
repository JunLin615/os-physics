import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Readout(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/thermal_readout.json").read_text())

    def test_switched_balance(self):
        result = solve(self.case)["readouts"]
        balance = result["deposited_over_capacity"]
        np.testing.assert_allclose(balance["range_K"], [1., 1.], rtol=0, atol=1e-15)
        self.assertGreater(np.ptp(balance["separate_range_K"]), .05)
        row = result["cooling"]
        low = 2*(np.exp(-.25)-np.exp(-.75))
        high = 2*(1-np.exp(-.25)+np.exp(-.75)-np.exp(-1.))
        np.testing.assert_allclose(row["range_K"], np.array([low, high])*(1-np.exp(-2)),
                                   atol=2e-15, rtol=0)
        self.assertGreater(np.ptp(row["separate_range_K"]), np.ptp(row["range_K"]))

    def test_zero_mode(self):
        for s in self.case["segments"]:
            s["conductance_W_K"] = [[0.]]
        row = solve(self.case)["readouts"]["cooling"]
        self.assertEqual(np.ptp(row["range_K"]), 0.)
        np.testing.assert_allclose(row["range_K"], 0., rtol=0, atol=1e-15)

    def test_invalid(self):
        for channel in ({}, {"end": [[1]]}, {"integral": [[1], [1]]}):
            with self.assertRaises(ValueError):
                solve(dict(self.case, readouts={"x": channel}))
