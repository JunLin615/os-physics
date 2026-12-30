from fractions import Fraction as F
from itertools import permutations
import unittest

from benchmarks.panel_shared_spill import shared_margin


class PulsePairs(unittest.TestCase):
    def test_same_grid_and_same_hypothesis(self):
        # Model 0 predicts (3,1), model 1 predicts (0,-1).
        # The largest difference, 4, changes both model and grid.
        split = [([0], b-a) for a, b in permutations([3, 1, 0, -1], 2) for _ in range(2)]
        args = ([([0], 0)], split, [1, 2], [[1, 2]]*2, [[0]*2]*2,
                1, [(0, 2, 1)], F(1, 20), 3, [2])
        for name, right, diff in (("all", 3, 4), ("same_grid", 2, 3),
                                  ("same_hypothesis", 1, 2), ("either", 2, 3)):
            result = shared_margin(*args, retained_only=True, pairs=name)
            self.assertEqual(result["root_model_K"], [diff/2]*2)
            support, = result["pair_support"]
            self.assertEqual((support["time_s"], support["left"], support["right"]), (1, 0, right))
            self.assertEqual(F(support["weight"]), F(1, 2))
            self.assertIn((support["row"], support["weight"]), result["dual"])
        with self.assertRaises(ValueError):
            shared_margin(*args, pairs="same_grid")
        with self.assertRaises(ValueError):
            shared_margin(*args, retained_only=True, pairs="missing")
