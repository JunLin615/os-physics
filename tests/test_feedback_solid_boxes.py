import unittest

import numpy as np

from benchmarks.feedback_solid_boxes import search


class FilmBoxes(unittest.TestCase):
    def test_full_range(self):
        row = search()
        self.assertEqual(row["unresolved"], [])
        fields = np.array([x["temperature_K"] for x in row["candidates"]])
        self.assertEqual(len(fields), 9)
        self.assertEqual(sum(abs(fields[:, 1]-fields[:, 2]) > 1.), 6)
        for T in fields:
            self.assertLess(abs(fields-T[::-1]).max(axis=1).min(), 1e-7)
        self.assertLess(max(x["residual_K"] for x in row["candidates"]), 1e-8)

    def test_budget(self):
        row = search(bins=600, budget=1)
        self.assertGreater(len(row["unresolved"]), 0)
        self.assertTrue(all(x["reason"] == "budget" for x in row["unresolved"]))
        with self.assertRaises(ValueError):
            search(watts=-1)
