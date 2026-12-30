import unittest

import numpy as np

from benchmarks.feedback_solid_source import study as crossings
from benchmarks.feedback_solid_source_tail import study


class SourceTail(unittest.TestCase):
    def test_redistributed_heat_rebalance(self):
        projected, half = study(fractions=(0., .5))["rows"]
        self.assertIn("unresolved", projected["trials"][0])
        self.assertIn("mean_interval_K", projected["trials"][-1])
        refined, = crossings(4, 2048, fractions=(.5,))["rows"]
        for a, b in zip(half["trials"], refined["trials"], strict=True):
            shift = np.linalg.norm(np.subtract(a["temperature_K"], b["temperature_K"]))
            self.assertGreater(shift, 1e-6)
            self.assertLess(shift, a["tail"]["radius_K"])
        low, high, hot = [t["mean_interval_K"] for t in half["trials"]]
        self.assertGreater(high[0]-low[1], .066)
        self.assertGreater(hot[0]-high[1], 6.)

    def test_failed_tail(self):
        row, = study(modes=256, fractions=(1.,))["rows"]
        self.assertIn("unresolved", row["trials"][0]["tail"])
