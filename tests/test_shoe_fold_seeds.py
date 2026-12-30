import unittest

from benchmarks.shoe_fold_seeds import scan


class FoldSeeds(unittest.TestCase):
    def test_acceptance_and_sign(self):
        out = scan()
        self.assertFalse(out["complete"])
        self.assertEqual(out["reference"]["warm_roots"], 0)
        self.assertEqual(out["solved"], 3)
        for trial in out["trials"]:
            self.assertEqual(trial["ideal_accepts"], "unresolved" not in trial)
            if trial["ideal_accepts"]:
                row, = trial["accepted_iterations"]
                a, b = row["last_signed_change_Pa"]
                self.assertLessEqual(a, b)
                self.assertLess(b, 0)
                self.assertEqual(-a, row["trace_Pa"][0])
        self.assertGreater(max(x["peak_difference_K"] for x in out["pairs"]), .00065)
