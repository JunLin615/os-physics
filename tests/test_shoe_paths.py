import unittest

from benchmarks.shoe_folds import balance
from benchmarks.shoe_paths import study


class Paths(unittest.TestCase):
    def test_stress_increment(self):
        evaluate = balance(14.)
        self.assertAlmostEqual(evaluate(14.)["stored_J"], 0., places=12)
        h = 1e-4
        rate = (evaluate(15+h)["dt_s"]-evaluate(15-h)["dt_s"])/(2*h)
        self.assertAlmostEqual(evaluate(15.)["derivative_s_K"], rate, places=8)

    def test_restart(self):
        low, high = study()["branches"]
        for branch in (low, high):
            for trial in branch["continuations"]:
                self.assertLess(abs(trial["residual_J"]), 1e-9)
                self.assertLess(abs(trial["difference_K"]), 1e-8)
                self.assertAlmostEqual(trial["expected"]["compression_N"],
                                       trial["restart"]["compression_N"], delta=1e-5)
        initial = high["first"]["end_K"]-low["first"]["end_K"]
        gaps = [b["expected"]["end_K"]-a["expected"]["end_K"]
                for a,b in zip(low["continuations"], high["continuations"])]
        self.assertGreater(gaps[0], initial)
        self.assertTrue(0 < gaps[-1] < initial)
