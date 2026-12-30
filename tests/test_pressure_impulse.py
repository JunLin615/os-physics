from fractions import Fraction as Q
import unittest

from benchmarks.stop_crossing import model
from os_physics import solve
from os_physics._pressure import _average


class Impulse(unittest.TestCase):
    def test_exact_linear_crossing(self):
        a = dict(approach_m=[-1]*6, gap_m=0, spring_N_m=8, node_error_m=0, gap_error_m=0)
        b = dict(a, approach_m=[3]*6)
        # Last 3/4 of unit duration, peak 24 N.
        self.assertEqual(_average(a, b, 4, 0), [9, 9])
        lo, hi = _average(a, b, 1, 0)
        self.assertEqual((lo, hi), (8, 12))
        uncertain = dict(a, gap_error_m=Q(1, 4))
        lo, hi = _average(uncertain, b, 16, 0)
        self.assertEqual((lo, hi), (Q(121, 16), Q(169, 16)))

    def test_missing_and_reordered(self):
        case = model()
        case["pressure_checks"] = {"right": dict(depth=0, time_panels=4)}
        def history():
            return solve(case)["anchors"]["right"]["pressure_check"]["history"]
        row = history()
        self.assertIsNone(row["impulse_N_s"])
        self.assertEqual(row["missing_indices"], [[0, 1], [1, 2]])
        case["thermal"]["snapshot_indices"] = [2, 0, 1]
        row = history()
        self.assertEqual(row["missing_indices"], [])
        self.assertAlmostEqual(row["impulse_N_s"][0], 2216.981132075477)
        self.assertAlmostEqual(row["impulse_N_s"][1], 2264.150943396232)
        self.assertEqual(case["pressure_checks"]["right"]["time_panels"], 4)
        case["pressure_checks"]["right"]["time_panels"] = 0
        with self.assertRaisesRegex(ValueError, "time_panels"):
            history()
