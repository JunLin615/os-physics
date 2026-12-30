import unittest
from benchmarks.axial_cycle_flux import study


class CycleFlux(unittest.TestCase):
    def test_time_refinement(self):
        coarse, fine = study(16), study(64)
        for row in (coarse, fine):
            self.assertEqual(len(row["crossings_s"]), 3)
            self.assertEqual(row["readings"][1]["compression_N"], 0.)
        for row, tolerance in ((coarse, .005), (fine, .0006)):
            self.assertAlmostEqual(row["crossings_s"][0], 3.812608, delta=tolerance)
        self.assertAlmostEqual(fine["readings"][0]["compression_N"], 187.074505, delta=.05)
        self.assertGreater(fine["readings"][2]["compression_N"], coarse["readings"][2]["compression_N"])
        self.assertLess(fine["crossings_s"][1], 6.51)
        self.assertGreater(fine["crossings_s"][2], 12.025)
        with self.assertRaises(ValueError):
            study(0)
