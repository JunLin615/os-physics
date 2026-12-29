import unittest
from unittest.mock import patch

from benchmarks.shoe_branches import roots
from benchmarks.shoe_tree import explore


class Tree(unittest.TestCase):
    def test_late_branch_after_detached_start(self):
        result = explore(steps=1, warm_only=True)
        self.assertEqual(len(result["leaves"]), 4)
        low, high = [t for t in result["trials"] if t["parent"] == 0]
        self.assertEqual(low["start_Pa"], high["start_Pa"])
        self.assertAlmostEqual(low["temperature_K"][0], 300.)
        # Independent axial equilibrium and heat balance give three roots.
        states = roots(.5)
        self.assertEqual(len(states), 3)
        rise, pressure = states[-1]
        self.assertAlmostEqual(high["temperature_K"][0], 300.+rise, places=6)
        self.assertAlmostEqual(high["compression_N"], pressure*1e-4, places=4)
        self.assertLess(states[1][0], rise)
        self.assertEqual(result["siblings"][1]["trials"], [2, 3])

    @patch("benchmarks.shoe_tree.uniform", return_value={"initial_K": [300.]})
    @patch("benchmarks.shoe_tree._advance")
    def test_only_solved_parents_continue(self, advance, model):
        state = dict(temperature_K=[310.], heat_J=-1.)
        advance.side_effect = [RuntimeError("first"), (state, {}),
                               (state, {}), RuntimeError("last")]
        result = explore(steps=1, warm_only=True)
        self.assertEqual(result["possible_paths"], 4)
        self.assertEqual(result["leaves"], [dict(path=(1, 2), heat_J=-2.)])
        self.assertEqual(result["trials"][0]["unresolved"], "first")
        self.assertEqual(result["trials"][3]["unresolved"], "last")
        self.assertEqual(advance.call_args.args[1], [310.])
        self.assertFalse(result["siblings"])

    def test_invalid_tree(self):
        for options in (dict(steps=2, max_trials=29), dict(steps=0),
                        dict(seeds=(1., 1.)), dict(seeds=(0., float("inf")))):
            with self.assertRaises(ValueError):
                explore(**options)
