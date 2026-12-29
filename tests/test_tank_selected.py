import unittest
from unittest.mock import patch

from benchmarks.tank_design import scenarios
from benchmarks.tank_windows import study


class SelectedMeters(unittest.TestCase):
    def test_both_logs_required(self):
        records = scenarios(2, indices=[0])
        row, = records[-1]
        self.assertLess(abs(row["balance_error_J"]), 1e-8)
        self.assertEqual(row["intervals"], [0, 5])
        args = dict(runs=2, indices=[0], total_delay_s=.8, wall_delay_s=.15, jump_W=.01)
        cuts = [1, 5, 6]
        # Reuse the integrated trajectory while varying only the electronics.
        with patch("benchmarks.tank_windows.scenarios", return_value=records):
            for total, wall in [(cuts, []), ([], cuts), ([], [])]:
                result = study(**args, total_resets=total, wall_resets=wall)
                self.assertFalse(result["unresolved"])
                self.assertFalse(result["missed"])
            result = study(**args, total_resets=cuts, wall_resets=cuts)
        found, = result["missed"]
        self.assertEqual(found["index"], 0)
        self.assertAlmostEqual(found["export_delta_J"], -1.55820456)
        # A quiet neighbour permits 0.08 W, one reset adds 0.01 W and
        # tolerance plus noise on the pulse permits another 0.08 W.
        for meter, peak in [("total", .832), ("wall", .194668125)]:
            self.assertAlmostEqual(found[meter]["required_s"], 1-.17/peak)

    def test_stable_indices(self):
        result = study(runs=2, indices=[93, 0])
        self.assertEqual(result["cases"], 2)
        self.assertEqual([r["index"] for r in result["missed"]], [93, 0])
        self.assertAlmostEqual(result["largest_found_J"], 1.796839, places=6)
        self.assertFalse(result["unresolved"])

    def test_invalid_inputs(self):
        for options in [dict(total_delay_s=-.1), dict(wall_delay_s=1.1)]:
            with self.assertRaises(ValueError):
                study(**options)
        for indices in [[56], [-1], [1, 1], [], [False]]:
            with self.assertRaises(ValueError):
                scenarios(indices=indices)
