from fractions import Fraction as Q
import unittest

from benchmarks.stop_impulse import ramp, study


class ImpulseReference(unittest.TestCase):
    def test_both_directions(self):
        for a, b in [(Q(-3), Q(2)), (Q(2), Q(-3))]:
            self.assertEqual(ramp(a, b), Q(2, 5))
        self.assertEqual(ramp(Q(-2), Q(-2)), 0)

    def test_missed_release(self):
        row = study(1, 4)
        # Free excess reaches zero at 25/6 s. Triangle half-width
        # is 35/6 s. Peak = 1.4 µm divided by total compliance.
        expected = (35/6)*1.4e-6/(2.e-9+.36*.02/(7.e10*1.e-4))
        self.assertAlmostEqual(row["rebalanced_N_s"], expected)
        self.assertLess(row["max_sample_error_N"], 1.e-8)
        a, b = row["field_interval_N_s"]
        self.assertLess(a, row["linear_motion_N_s"])
        self.assertGreater(b, row["linear_motion_N_s"])
        self.assertLess(b, expected)
        self.assertGreater(row["linear_force_N_s"], expected)

    def test_event_aligned(self):
        row = study(12, 1)
        self.assertEqual((row["force_bias_N_s"], row["motion_bias_N_s"]), (0., 0.))
        self.assertLess(row["max_sample_error_N"], 1.e-8)
