import unittest

from benchmarks.shoe_branches import model, roots
from os_physics.stop_starts import compare


class Starts(unittest.TestCase):
    def test_missed_middle(self):
        branches = roots(1.)
        self.assertEqual(len(branches), 3)
        self.assertEqual(len(roots(.25)), 1)
        data = model(1, 1.)
        result = compare(data, [0., 2e6])
        self.assertEqual(data["stop_feedback"]["initial_Pa"], 1.)
        self.assertEqual(result["solved"], 2)
        self.assertAlmostEqual(result["pairs"][0]["peak_difference_K"], branches[2][0], places=7)
        self.assertAlmostEqual(result["pairs"][0]["peak_difference_N"], branches[2][1]*1e-4, places=5)

    def test_keep_failure(self):
        data = model(1, 0.)
        data["stop_feedback"]["max_iterations"] = 3
        result = compare(data, [0., 2e6])
        self.assertEqual(result["solved"], 1)
        self.assertIn("mismatch", result["trials"][1]["unresolved"])
        self.assertFalse(result["pairs"])
        with self.assertRaises(ValueError):
            compare(data, [0., 0.])
