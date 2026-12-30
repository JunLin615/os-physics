import unittest

from benchmarks.stop_gradient import study
from benchmarks.stop_ramp import compare


class Critical(unittest.TestCase):
    def test_uniform_peak(self):
        for gap in (420e-9, 500e-9):
            peak, = study(axial=1, gap_m=gap)["detached_maxima"]
            self.assertAlmostEqual(peak["time_s"], 4.375, places=11)
            self.assertTrue(459e-9 < peak["critical_gap_m"] < 462e-9)

    def test_time_and_space(self):
        cases = compare(steps=8)["cases"]
        for key, expected in (("fem", 440.306), ("backward", 435.824), ("continuous", 431.739)):
            peak, = cases[key]["detached_maxima"]
            self.assertAlmostEqual(peak["critical_gap_m"]*1.e9, expected, delta=.001)
            self.assertTrue(5. < peak["time_s"] < 6.25)
            self.assertEqual(peak["critical_gap_m"] > 440e-9, cases[key]["impulse_range_N_s"][0] > 0)
