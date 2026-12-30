from fractions import Fraction as F
import unittest

from benchmarks.panel_heater_spill import patch_limits, spill_energy


class SpillMoments(unittest.TestCase):
    def test_uniform_and_balanced_shapes(self):
        uniform = spill_energy(.51, 5000)
        self.assertEqual(spill_energy(.51, 9000, 5000), uniform)
        self.assertGreaterEqual(spill_energy(.51, 9000, 5510, 0.), spill_energy(.51))
        # An RMS ceiling bounds the total second moment. With a
        # balanced split, a weak-side concentration can still matter.
        self.assertLess(spill_energy(.51, 9000, 5510, 0.), spill_energy(.51, 9000, 5510))
        self.assertEqual(spill_energy(.51, 9000, 5510), spill_energy(-.51, 9000, 5510))
        self.assertEqual(spill_energy(.51, 9000, 9000), spill_energy(.51, 9000))
        for args in ((None, 5000, None), (9000, 4999, 0), (9000, 6000, -.001)):
            with self.assertRaises(ValueError):
                spill_energy(.51, *args)

    def test_half_power_limit_and_cauchy_extremizer(self):
        # RMS 6250 gives power half-difference 37.5 mW.
        lo, hi = patch_limits(.51, 10000, 6250)
        self.assertEqual(hi[0], F(7, 80))
        self.assertEqual(lo[0], F(1, 80))
        rows = patch_limits(.51, 10000, 6250, F(1, 40))
        self.assertEqual(rows[1][0]-rows[1][1], F(1, 40))
        self.assertLess(max(r[-1] for r in rows), max(lo[-1], hi[-1]))
