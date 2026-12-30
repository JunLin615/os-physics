import unittest

from benchmarks.fin_train import matched, study


class MatchedTrains(unittest.TestCase):
    def test_prefix_and_constraints(self):
        for short, long in zip(matched(2), matched(8)):
            self.assertEqual(long["boundary_K"][::4], [300.]*10)
            self.assertEqual(long["boundary_K"][-5:], [300.]*5)
            self.assertTrue(all(300 <= v <= 300.05 for v in long["boundary_K"]))
            for x, y in zip(short["boundary_K"][:9], long["boundary_K"]):
                self.assertAlmostEqual(x, y, places=10)
        for n in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                matched(n)

    def test_record_and_stop(self):
        out = study()
        self.assertLess(max(map(abs, out["nominal_sample_difference_K"])), 1e-10)
        self.assertLess(max(out["max_speed_K_s"]), 1.)
        self.assertGreater(min(out["nominal_exposure_difference_K"]), .002)
        self.assertGreater(out["after_stop_K"], .0004)
