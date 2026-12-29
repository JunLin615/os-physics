import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.thermal_slopes import solve


class GroupRates(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/thermal_zones.json").read_text())

    def test_two_distinct_drifts(self):
        groups = {"right": "B", "left": "A"}
        result = solve(**self.case, rate_groups=groups)
        lo, hi = result["maximum"]["duration_s"]
        self.assertLessEqual(lo, np.sqrt(2))
        self.assertGreaterEqual(hi, np.sqrt(2))
        self.assertLess(hi-lo, 5e-6)
        witness = result["maximum"]["witness"]["rates_K_s"]
        self.assertEqual(witness["left"][1], -8)
        self.assertEqual(witness["right"][1], 8)
        groups["right"] = "A"
        common = solve(**self.case, rate_groups=groups)
        self.assertEqual(common["maximum"], solve(**self.case)["maximum"])

    def test_interior_transition(self):
        # The higher channel everywhere controls the union. A third,
        # much colder channel in its group has a nonzero nominal rate.
        y, r = [319]*4, [0]*4
        row = solve([0, 1, 2, 3], {"a": y, "b": [310]*4, "c": [300]*4},
                    {"a": r, "b": r, "c": [2]*4}, 320, 8, panels=2,
                    rate_groups={"b": "y", "c": "x", "a": "x"})
        ref = solve([0, 1, 2, 3], y, r, 320, 8, panels=2)
        for key in ("minimum", "maximum"):
            self.assertEqual(row[key]["duration_s"], ref[key]["duration_s"])
            witness = row[key]["witness"]["rates_K_s"]
            np.testing.assert_allclose(np.subtract(witness["c"], witness["a"]), 2)

    def test_invalid(self):
        for group in ({}, {"left": "a", "right": ""}, ["a", "b"]):
            with self.assertRaisesRegex(ValueError, "rate group"):
                solve(**self.case, rate_groups=group)
        with self.assertRaisesRegex(ValueError, "max_edges"):
            solve(**self.case, rate_groups={"left": "a", "right": "b"}, max_edges=500)
