import unittest

from benchmarks.shoe_exact_stop import audit, trace


class DirectContact(unittest.TestCase):
    def test_planar_replay(self):
        row = trace()
        result = audit(row)
        self.assertEqual(result["increment_sum_native"]["mismatch_Pa"], row["mismatch_Pa"])
        self.assertLess(result["equilibrium_exact"]["mismatch_Pa"], 1e-6)
        row["pressures_Pa"][0] += .1
        with self.assertRaisesRegex(ValueError, "reproduce"):
            audit(row)

    def test_inactive(self):
        row = trace()
        row["load"] = [0.]*len(row["load"])
        with self.assertRaisesRegex(ValueError, "full contact"):
            audit(row)
