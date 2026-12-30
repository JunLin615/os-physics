import unittest

from benchmarks.panel_excitation import direct, margin, predicted, study


class Direct(unittest.TestCase):
    def test_background_and_split_cancel(self):
        def build(a, b):
            return lambda t: 3*t+5*(a+b)+a
        self.assertAlmostEqual(direct(build, .5, .05), .5)
        self.assertEqual(predicted({"bias_K": [-.125, 0.]}, 1., .25, .125), [.5, 1.375])
        self.assertEqual(margin([0, 1], [1, 2]), 0.)
        self.assertEqual(margin([2, 3], [0, 1]), 1.)

    def test_selection(self):
        row = study([.001, .2])
        self.assertEqual(row["selected_s"], .2)
        self.assertLess(row["candidates"][0]["worst_gap_K"], 0.)
        self.assertGreater(row["candidates"][1]["worst_gap_K"], .005)
        self.assertEqual([r["feasible"] for r in row["checked"].values()], [False, False, True])
        with self.assertRaises(ValueError):
            study([.02], relative=-.1)
