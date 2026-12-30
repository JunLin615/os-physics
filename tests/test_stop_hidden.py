import unittest

from benchmarks.stop_hidden import study


class Hidden(unittest.TestCase):
    def test_missing_peak_and_bad_impulse(self):
        coarse, fine = study(8), study(16)
        self.assertTrue(coarse["missed"])
        self.assertEqual(coarse["impulse_N_s"], 0.)
        self.assertFalse(fine["missed"])
        exact = fine["reference"]
        self.assertAlmostEqual(fine["peak_sample_N"], exact["peak_N"])
        self.assertAlmostEqual(fine["impulse_N_s"]/exact["impulse_N_s"], 1.875)
        for t, event in zip(exact["half_peak_s"], fine["crossings"]):
            lo, hi = event["bracket_s"]
            self.assertLessEqual(lo, t)
            self.assertGreaterEqual(hi, t)
            self.assertLessEqual(hi-lo, 1.e-6)
