import unittest

import numpy as np

from benchmarks.base_probe_clock import log_panels, study
from benchmarks.base_probe_gain import study as direct
from benchmarks.base_probes import request
from os_physics.sensor_log import reduce_logs


class ProbeClock(unittest.TestCase):
    def test_log_knots_and_uncovered(self):
        probe = request()["relative_probes"]["side"]
        windows = np.array(probe["windows_s"])
        coverage, pieces = log_panels(windows, probe["log"], [-.006, .003])
        self.assertEqual(coverage, [-.006, .002])
        self.assertGreater(len(pieces), 2)
        for low, high, controls in pieces:
            for u in (.125, .5, .875):
                spec = dict(probe["log"], clock_offset_s=low+u*(high-low))
                exact = reduce_logs(windows, {"side": spec})["side"]["readings_m"]
                calculated = controls @ [(1-u)**2, 2*u*(1-u), u*u]
                np.testing.assert_allclose(calculated, exact, atol=1e-18, rtol=0.)
        self.assertEqual(log_panels(windows, probe["log"], [.003, .004]), (None, []))

    def test_inner_outer_against_direct(self):
        args = [.95, 1.05], [.5e-6, 3e-6]
        row = study([.005], [-.001, .003], *args, 9, 1e-14)["rows"][0]
        cells = row["candidates"][0]["cells"]
        self.assertEqual({c["status"] for c in cells}, {"compatible", "unresolved", "excluded"})
        offsets = [sum(c["offsets_s"])/2 for c in cells]
        for cell, sample in zip(cells, direct([.005], offsets, *args)["rows"], strict=True):
            gain = sample["candidates"][0].get("joint_gain")
            if cell["common_gain"] is not None:
                self.assertLessEqual(gain[0], cell["common_gain"][0])
                self.assertGreaterEqual(gain[1], cell["common_gain"][1])
            if gain is not None:
                self.assertLessEqual(cell["possible_gain"][0], gain[0])
                self.assertGreaterEqual(cell["possible_gain"][1], gain[1])
