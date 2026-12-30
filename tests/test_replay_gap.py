from fractions import Fraction
import unittest

from benchmarks.replay_gap import reference, scan


class Gap(unittest.TestCase):
    def test_closed_open_touching(self):
        self.assertEqual(reference(Fraction("2.4e-6"), False)["state"], "touching")
        self.assertAlmostEqual(reference(Fraction("1e-6"), False)["compression_N"], 24500/53)
        self.assertEqual(reference(Fraction("3e-6"), False)["compression_N"], 0.)

    def test_near_switch_keeps_raw_decision(self):
        low, near, high = scan([-10000, 25, 10000])
        self.assertGreater(low["compression_N"], 1.e-9)
        self.assertEqual(high["compression_N"], 0.)
        self.assertEqual(near["represented"]["state"], "open")
        self.assertEqual(near["nominal_material"]["state"], "open")
        self.assertEqual(near["presence_disagrees"], near["compression_N"] > 0)
        self.assertEqual(float.fromhex(near["gap_hex"]), near["gap_m"])
