import unittest

from benchmarks.replay_rank import probe


class Rank(unittest.TestCase):
    def test_strict(self):
        result = probe([[2, 0], [0, 1]], .5)
        below, equal, above = result["decisions"]
        self.assertTrue(equal["nominal"])
        for row, rank in zip((below, equal, above), (2, 1, 1)):
            self.assertEqual(set(row["ranks"].values()), {rank})
            self.assertFalse(row["disagreement"])

    def test_wide(self):
        result = probe([[3., 4., 0.]], 1e-8)
        self.assertEqual(result["targets"], 3)
        nominal, = [r for r in result["decisions"] if r["nominal"]]
        self.assertEqual(set(nominal["ranks"].values()), {1})

    def test_invalid(self):
        for a in ([[0]], [[float("inf")]], [1]):
            with self.assertRaises(ValueError):
                probe(a, .1)
