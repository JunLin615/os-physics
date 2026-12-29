import unittest

from benchmarks.tank_rates import minimum


class ContinuousPeriods(unittest.TestCase):
    def check(self, panels, jump):
        return minimum(dict(a=[.1, .05, .1], b=[0]*3), dict(a=.1, b=.1),
                       [.7, .8, .9, 1., 1.1], resets=[1, 2], cuts=[1, 2], reset_s=.2,
                       radius_W=0, bias_W=.095, jump_W=jump, panels=panels)

    def test_exclude_between_menu_ticks(self):
        # The middle width must be .8, with a -.05 W zero. Outer
        # averages are at least .09 W, so the jump must reach .04 W.
        self.assertNotIn("continuous_excluded", self.check(1, .039))
        for panels in (4, 8):
            self.assertTrue(self.check(panels, .039)["continuous_excluded"])
            row = self.check(panels, .04)
            self.assertAlmostEqual(row["continuous_lower_ppm"], 200000, places=4)
            self.assertAlmostEqual(row["minimum_menu_ppm"], 200000, places=4)

    def test_degenerate_width_and_inputs(self):
        for value in (0, True, 2.5):
            with self.assertRaisesRegex(ValueError, "panel"):
                self.check(value, .04)
        row = minimum(dict(a=[0], b=[0]), dict(a=0, b=0), [1], panels=4)
        self.assertEqual(row["minimum_menu_ppm"], 0.)
