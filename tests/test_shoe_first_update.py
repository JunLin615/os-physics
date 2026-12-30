import json
import unittest

from benchmarks.shoe_first_update import audit, trace


class Update(unittest.TestCase):
    def test_roundtrip(self):
        record = json.loads(json.dumps(trace()))
        self.assertEqual(len(record["solves"]), 2)
        result = audit(record)
        self.assertTrue(all(result["equal"].values()))
        for row in result["prefixes"]:
            self.assertTrue(all(row["first_equal"].values()))
            self.assertEqual(row["mismatch_Pa"], record["mismatch_Pa"])

    def test_incompatible(self):
        record = trace()
        record["solves"][0]["rhs"][0] += 1.
        with self.assertRaisesRegex(ValueError, "right-hand side"):
            trace(record, 1)
        record["load"][0] += 1.
        with self.assertRaisesRegex(ValueError, "loads"):
            trace(record, swap_bulk=True)
        record["case"]["initial_K"][0] = 312.
        with self.assertRaisesRegex(ValueError, "case"):
            audit(record)
