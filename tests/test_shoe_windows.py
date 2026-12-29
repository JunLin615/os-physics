import unittest

from benchmarks.shoe_windows import audit, difference, windows


class EdgeWindows(unittest.TestCase):
    def test_clipped_and_multiple(self):
        a = windows(range(6), [1., -1., 1., 0., -1., 1.])
        self.assertEqual(a, [(0., .5), (1.5, 3.), (4.5, 5.)])
        self.assertAlmostEqual(difference(a, [(0., 2.)]), 2.5)
        self.assertEqual(windows([0, 1, 2], [-1, 0, -1]), [])

    def test_grazing_shifts_under_refinement(self):
        a, b, c = audit(subdivisions=32, shapes=((2,2,1), (2,2,2)))["rows"]
        self.assertFalse(a["coarse_windows_s"])
        self.assertAlmostEqual(a["positive_s"], .0047, delta=3e-5)
        self.assertLess(b["difference_from_first_s"], 2e-6)
        self.assertLess(a["sampled_front_range_m"][0], .004916422)
        self.assertEqual(c["windows_s"], [(.25, 1.)])
        self.assertLess(c["sampled_front_range_m"][1], .00491)
        self.assertAlmostEqual(c["difference_from_first_s"], .75-a["positive_s"])

    def test_outside(self):
        for row in audit(y_um=-1, shapes=((2,2,1),))["rows"]:
            self.assertIn("unresolved", row)
            self.assertNotIn("positive_s", row)
