import unittest

from benchmarks.stop_hidden import setup
from os_physics import solve
from os_physics._crossings import _peak


class FreePeak(unittest.TestCase):
    def test_competing_samples(self):
        peak = _peak([1, 0], [0, 2], [0, 0])
        self.assertEqual(peak, dict(sample=1, fraction=.5, excess_m=2.))
        self.assertEqual(_peak([3], [1], [0])["fraction"], 0.)
        self.assertEqual(_peak([0], [1], [2])["fraction"], 1.)

    def test_hidden_reversal(self):
        case, reference = setup(8)
        spec = case["thermal"]["stop_crossings"]["readout"]
        spec["free_peak"] = True
        result = solve(case)
        row = result["fields"]["stop_crossings"]["readout"]
        self.assertEqual(row, solve(result["case"])["stop_crossings"]["readout"])
        peak = row["intervals"][0]["detached_peak"]
        self.assertAlmostEqual(peak["time_s"], 4.375)
        self.assertAlmostEqual(peak["excess_m"]*1.e9, 1.5)
        self.assertEqual(len(row["crossings"]), 2)
        for event, t in zip(row["crossings"], reference["half_peak_s"]):
            self.assertLessEqual(event["bracket_s"][0], t)
            self.assertGreaterEqual(event["bracket_s"][1], t)

    def test_stiffness_change(self):
        case, _ = setup(1)
        case["thermal"]["stop_crossings"]["readout"]["free_peak"] = True
        case["materials"]["metal"]["stiffness_law"] = dict(
            slope_per_K=.001, range_delta_K=[-1, 11])
        with self.assertRaisesRegex(ValueError, "fixed stiffness"):
            solve(case)
