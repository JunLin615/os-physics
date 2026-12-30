from fractions import Fraction as Q
import unittest

from benchmarks.replay_gap_geometry import envelope, study


class Geometry(unittest.TestCase):
    def test_closed_nominal_and_partial(self):
        data = study(0, 0)
        self.assertEqual(data["flat_low_N"][0], data["compression_N"][0])
        self.assertAlmostEqual(data["compression_N"][0], 16.50943396226)
        self.assertLessEqual(data["compression_N"][0], 17.41576)
        self.assertGreater(data["compression_N"][1], 49.52831)

    def test_minimum_at_larger_normal(self):
        # Long bar, no gap. Series axial compliance dominates.
        data = envelope([1, 1], [1, 1], [.5, 1], 0, 0, 0)
        self.assertLess(data["compression_N"][0], data["flat_low_N"][0])
        self.assertEqual(data["compression_N"][0], data["flat_high_N"][0])

    def test_no_pressure_and_bad_inputs(self):
        data = envelope([1, 1], [1, 1], [1, 1], Q(1, 1000), 0, 0)
        self.assertEqual(data["compression_N"][0], 0.)
        self.assertLess(data["compression_N"][1], 1.e-20)
        for dims in [(-1, 0), (10, -1), (20, 500000)]:
            with self.assertRaises(ValueError):
                study(*dims)
