from copy import deepcopy
import unittest

from benchmarks.installed_matrix import NAMES, matrix


class InstalledMatrix(unittest.TestCase):
    def setUp(self):
        self.record = dict(revision="fixed", runtime=["A"], inputs=[[s, "hash"] for s in NAMES],
                           results=[dict(load=[0., 1], active=True) for _ in NAMES])

    def test_order_and_intersection(self):
        self.assertEqual(len(NAMES), 90)
        self.assertEqual(len(set(NAMES)), 90)
        b, c = deepcopy(self.record), deepcopy(self.record)
        b["results"][0]["load"][0] = -1e-300
        c["results"][1]["load"][1] = 2
        c["results"][1]["active"] = 1
        result = matrix([self.record, b, c])
        self.assertEqual(result["common"], NAMES[2:])
        first, second = result["stacks"]
        self.assertEqual(first["cumulative_equal"], 89)
        self.assertEqual(second["cumulative_equal"], 88)
        self.assertEqual(second["fields_equal"], 89)
        self.assertTrue(first["changes"][NAMES[0]][0]["sign_changes"])
        kind, number = second["changes"][NAMES[1]]
        self.assertEqual(kind["kind"], "type")
        self.assertTrue(number["integer_changes"])

    def test_reject_mixed_versions_and_missing_rows(self):
        for key, value in (("revision", "other"), ("inputs", self.record["inputs"][::-1]),
                           ("results", self.record["results"][:-1]),
                           ("results", [{"value": float("inf")}]*90)):
            with self.assertRaises(ValueError):
                matrix([self.record, dict(self.record, **{key: value})])
        changed = deepcopy(self.record)
        changed["inputs"][0][1] = "other"
        with self.assertRaises(ValueError):
            matrix([self.record, changed])
