import unittest
from copy import deepcopy

from benchmarks.shoe_rounding import scan, trace


class Rounding(unittest.TestCase):
    def test_report(self):
        frozen = trace()
        copy = deepcopy(frozen)
        out = scan(frozen, .01)
        self.assertEqual(frozen, copy)
        self.assertEqual(out["baseline_Pa"], frozen["mismatch_Pa"])
        self.assertFalse(out["straddles"])
        self.assertEqual(len(out["perturbations"]), 2*len(frozen["free"]))
        for row in out["perturbations"]:
            self.assertGreater(row["direction"]*row["delta_m"], 0.)
            self.assertEqual(row["dof"], frozen["free"][row["index"]])

    def test_guards(self):
        frozen = trace()
        frozen["solves"][0]["rhs"][0] += 1.
        self.assertIn("unresolved", scan(frozen))
        with self.assertRaises(ValueError):
            scan(frozen, 0.)
