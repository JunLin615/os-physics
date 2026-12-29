import unittest

from benchmarks.shoe_split_turn import continuation, study


class NearTurn(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.start = study()["trials"][2]["end_K"]

    def test_both_sides(self):
        result = continuation(self.start)
        corner = result["turn"]["corner_K"]
        self.assertAlmostEqual(result["turn"]["step_s"], 2.8444261, places=6)
        previous = float("inf")
        for row in result["pairs"]:
            self.assertLess(row["separation_K"], previous)
            previous = row["separation_K"]
            self.assertLess(row["lower"]["corner_K"], corner)
            self.assertGreater(row["upper"]["corner_K"], corner)
            for branch in ("lower", "upper"):
                self.assertLess(row[branch]["substitution_J"], 1e-9)
                self.assertGreater(row[branch]["above_bath_K"], 0.)
        self.assertAlmostEqual(previous, .0332994, places=5)

    def test_missing_seed_and_retry(self):
        first, second = continuation(self.start, excess_s=[100., .001])["pairs"]
        self.assertNotIn("separation_K", first)
        self.assertIn("unresolved", first["upper"])
        self.assertIn("separation_K", second)
        for bad in ([], [0.], [.1, .2], [float("nan")]):
            with self.assertRaises(ValueError):
                continuation(self.start, excess_s=bad)
