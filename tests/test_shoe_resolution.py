import unittest

from benchmarks.shoe_folds import dense_coupon
from benchmarks.shoe_work import check, study


class WorkResolution(unittest.TestCase):
    def test_invalid_controls(self):
        with self.assertRaises(ValueError):
            dense_coupon(tolerance_N=0.)
        with self.assertRaises(ValueError):
            check([], 1, "lumped", 8, max_step_s=float("nan"))

    def test_step_cap(self):
        start = study()["trials"][1]["end_K"]
        rows = [check(start, 1, "lumped", 32, max_step_s=dt, tolerance_N=1e-11)
                for dt in (.25,.01)]
        a,b = [row["holds"][-1] for row in rows]
        self.assertGreater(b["evaluations"], a["evaluations"])
        self.assertAlmostEqual(b["area_m2"]*1e6, a["area_m2"]*1e6, places=4)
        self.assertLess(abs(b["imbalance_J"]["fine"]), 2e-9)
