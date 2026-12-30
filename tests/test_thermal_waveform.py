import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Waveform(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).parents[1]/"examples/thermal_waveform.json").read_text())

    def test_shared_history(self):
        r = solve(self.data)["readouts"]
        a = r["independent"]
        b = r["shared"]
        self.assertEqual(a["range_K"], b["range_K"])
        self.assertLess(max(map(abs, b["waveform_range_K"])), 1e-14)
        self.assertGreater(a["waveform_range_K"][1], .077)
        # Independent endpoint pair in one segment, central impulse in the other.
        high = .5*(1+np.exp(-1))-np.exp(-.5)
        self.assertGreaterEqual(a["waveform_range_K"][1], high)

    def test_two_rates_opposite_signs(self):
        self.data.update(capacity_J_K=[[1, 0], [0, 1]], initial_rise_K=[0, 0],
                         readouts={"x":dict(end=[[1, -1]], integral_per_s=[[0, .5]], waveform_panels=64)})
        self.data["segments"] = [dict(self.data["segments"][0], impulses_J=[[1, 1]],
                                      conductance_W_K=[[1, 0], [0, 4]])]
        row = solve(self.data)["readouts"]["x"]
        lo, hi = row["waveform_range_K"]
        self.assertLess(hi-lo, np.ptp(row["range_K"]))
        # Enumerate all two-point distributions of mean .5 on a finer grid.
        a = np.arange(200)[:, None]/400
        b = 1-a.T
        def response(t):
            return np.exp(t-1)-np.exp(4*(t-1))+.125*(1-np.exp(4*(t-1)))
        mean = ((b-.5)*response(a)+(.5-a)*response(b))/(b-a)
        self.assertLessEqual(lo, mean.min())
        self.assertGreaterEqual(hi, mean.max())

    def test_invalid_groups(self):
        for ids in ([], [["a"], [""]], [["x"], []]):
            self.data["readouts"]["shared"]["waveform_ids"] = ids
            with self.assertRaises(ValueError):
                solve(self.data)
        self.setUp()
        self.data["segments"][1]["support_s"] = [[.1, 1]]
        with self.assertRaisesRegex(ValueError, "identical"):
            solve(self.data)

    def test_rate_bound(self):
        self.data["segments"] = [dict(self.data["segments"][0], max_rate_per_s=[2.])]
        self.data["readouts"] = {"x":dict(end=[[1]], waveform_panels=64)}
        row = solve(self.data)["readouts"]["x"]
        a, b = row["waveform_range_K"]
        # A unit mass with density at most two. Integrate the exponential
        # directly in the central half and the two outer quarters.
        lower = 2*(np.exp(-.25)-np.exp(-.75))
        upper = 2*(1-np.exp(-.25)+np.exp(-.75)-np.exp(-1.))
        self.assertLessEqual(a, lower)
        self.assertGreaterEqual(b, upper)
        self.assertLess(max(lower-a, b-upper), 1e-4)
