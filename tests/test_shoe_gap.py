import unittest

from benchmarks.shoe_gap import crossing


class Gap(unittest.TestCase):
    def test_implicit_false_contact(self):
        ref = crossing()
        step = crossing(steps=1)
        self.assertAlmostEqual(ref["crossing_um"], 5.08893952, places=6)
        self.assertLess(ref["crossing_um"], 5.12)
        self.assertGreater(step["crossing_um"], 5.12)
        for r in (ref, step):
            self.assertLess(abs(r["trials"][-1]["pressure_Pa"]), .1)
            self.assertGreater(r["trials"][-1]["compression_N"], 500.)

    def test_no_bracket(self):
        r = crossing(steps=1, bounds_um=(5.2, 5.3))
        self.assertEqual(len(r["trials"]), 2)
        self.assertIn("unresolved", r)
        with self.assertRaises(ValueError):
            crossing(steps=0)

    def test_condensed_root(self):
        r = crossing(condensed=True)
        self.assertAlmostEqual(r["crossing_um"], 5.08893952, places=6)
        with self.assertRaises(ValueError):
            crossing(steps=1, condensed=True)
