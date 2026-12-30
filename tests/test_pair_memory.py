import json
import math
from pathlib import Path
import unittest

from os_physics import solve


class Memory(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/pair_memory.json").read_text())
        self.rows = self.case["events"]

    def test_saturated(self):
        result = solve(self.case)
        self.assertEqual(result["status"], "witness")
        self.assertFalse(result["reset_possible"])
        lo, hi = result["inner_per_s"]
        self.assertLess(lo, math.log(2))
        self.assertGreater(hi, math.log(2))
        self.assertEqual(result["witness"]["entry_norm_Pa"][1], [1.5]*2)
        for key in ("witness", "reset", "carried"):
            budget = result[key]
            for i in (0, 1):
                self.assertAlmostEqual(sum(budget[name][i] for name in
                    ("offline_drop_J", "projection_drop_J", "retained_J")), 8.)

    def test_incompatible(self):
        self.rows[1]["entry_norm_Pa"] = [.49, .51]
        for row in self.rows:
            self.assertEqual(solve(dict(self.case, events=[row]))["status"], "witness")
        self.assertEqual(solve(self.case)["status"], "excluded")

    def test_reset_and_zero(self):
        for row in self.rows:
            row["entry_norm_Pa"] = [0., 0.]
        self.assertTrue(solve(self.case)["reset_possible"])
        self.assertEqual(solve(self.case)["status"], "excluded")
        self.rows[0]["exit_norm_Pa"] = self.rows[1]["entry_cap_Pa"] = 0.
        self.assertEqual(solve(self.case)["inner_per_s"], [0., 3.])

    def test_no_spurious_exact_witness(self):
        self.rows[0]["entry_norm_Pa"] = [4., 4.]
        result = solve(self.case)
        self.assertEqual(result["status"], "unresolved")
        lo, hi = result["outer_per_s"]
        self.assertLessEqual(lo, math.log(2))
        self.assertGreaterEqual(hi, math.log(2))
        self.rows[0]["entry_norm_Pa"] = [5., 5.]
        self.case["maximum_rate_per_s"] = 0
        self.assertEqual(solve(self.case)["inner_per_s"], [0., 0.])

    def test_invalid(self):
        for key, x in (("entry_cap_Pa", -1.), ("entry_norm_Pa", [4., 2.]),
                       ("gap_s", 0), ("exit_norm_Pa", False), ("area_m2", 0.)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, events=[dict(self.rows[0], **{key:x})]))
