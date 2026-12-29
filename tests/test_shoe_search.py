import unittest

from benchmarks.shoe_paths import study
from benchmarks.shoe_search import search


class Search(unittest.TestCase):
    def test_hidden_pair(self):
        reference = study()
        result = search(reference["first_dt_s"])
        self.assertGreater(min(result["endpoint_J"]), 0.)
        self.assertLess(result["minimum_J"], -1e-5)
        self.assertEqual(len(result["brackets"]), 2)
        for bracket, exact in zip(result["brackets"], reference["branches"]):
            self.assertAlmostEqual(bracket["root_K"], exact["first"]["end_K"], places=8)
            self.assertLess(abs(bracket["residual_J"]), 1e-9)
            self.assertLess(abs(bracket["mismatch_K"]), 1e-8)
            end = exact["continuations"][1]["expected"]["end_K"]
            self.assertAlmostEqual(bracket["right_K"][2], end, places=8)

    def test_unresolved(self):
        below = search(1.520525832640562)
        self.assertEqual(len(below["brackets"]), 2)
        self.assertTrue(all("unresolved" in item for item in below["brackets"]))
        for result in [search(1.520535832640562), search(tolerance_J=.001)]:
            self.assertIn("multiplicity", result["unresolved"])
            self.assertEqual(result["brackets"], [])
        with self.assertRaises(ValueError):
            search(lower_K=320)
