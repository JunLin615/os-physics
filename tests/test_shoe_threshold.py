import unittest

from benchmarks.shoe_threshold import crossing


class Threshold(unittest.TestCase):
    def test_root(self):
        r = crossing()
        self.assertAlmostEqual(r["crossing_um"], 5.005985, places=5)
        self.assertLess(abs(r["residual_s"]), 1e-7)
        self.assertTrue(all(abs(t["covered_m2"]-2e-7) < 1e-18 for t in r["trials"]))

    def test_no_bracket(self):
        r = crossing(bounds_um=(5.04, 5.1))
        self.assertIn("unresolved", r)
        self.assertEqual(len(r["trials"]), 2)
        with self.assertRaises(ValueError):
            crossing(target_s=.5)
