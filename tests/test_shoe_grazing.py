import unittest

import numpy as np

from benchmarks.shoe_grazing import audit, peaks


class Grazing(unittest.TestCase):
    def test_parabola(self):
        t = np.linspace(0, 1, 6)
        for height in (-.005, 0., .005):
            row, = peaks(t, height-(t-.5)**2)
            self.assertAlmostEqual(row["time_s"], .5)
            self.assertAlmostEqual(row["predicted_Pa"], height)
        self.assertFalse(peaks(t, .02-(t-.5)**2))

    def test_hidden_pair(self):
        report = audit()
        self.assertLess(report["max_sample_Pa"], -4.)
        self.assertFalse(report["linear_events"])
        row, = report["proposals"]
        self.assertAlmostEqual(row["checked_peak_Pa"], .52046, delta=.001)
        self.assertAlmostEqual(row["linear_duration_s"], .004698, delta=2e-6)
        for bracket, event in zip(row["brackets_s"], row["checked_events"], strict=True):
            self.assertLess(bracket[0], event["time_s"])
            self.assertLess(event["time_s"], bracket[1])

    def test_shift(self):
        row, = audit(y_um=4916.421, subdivisions=16)["proposals"]
        self.assertLess(row["check_max_Pa"], -4.)
        self.assertEqual(row["status"], "unresolved")
        self.assertNotIn("linear_duration_s", row)
