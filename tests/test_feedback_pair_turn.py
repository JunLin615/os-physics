import unittest

from benchmarks.feedback_pair import candidates
from benchmarks.feedback_pair_turn import neighbors, turns


class PairTurn(unittest.TestCase):
    def test_missed_pair(self):
        rows, failed, _ = turns(8, .0001)
        self.assertGreater(failed, 0)
        _, x, f = min(rows)
        self.assertAlmostEqual(f, .26672589, places=7)
        low, high = neighbors(x, f, dynamic=True)
        self.assertFalse(high["roots"])
        a, b = low["roots"]
        self.assertLess(a["growth_per_s"], 0)
        self.assertGreater(b["growth_per_s"], 0)
        self.assertLess(b["pair_K"][1]-a["pair_K"][1], .005)
        for hit in (a, b):
            self.assertLess(max(map(abs, hit["matrix_residual_K"])), 1e-9)
            for path in hit["paths"]:
                self.assertLess(abs(path["imbalance_J"]), 1e-12)
        scanned, _ = candidates(low["share"], 600)
        self.assertFalse(any(abs(p[1]-x) < .05 for p in scanned))

    def test_domain(self):
        with self.assertRaises(ValueError):
            turns(1, .1)
        with self.assertRaises(ValueError):
            list(neighbors(300, .3))
