import unittest

from benchmarks.skew_cooling import compare


class SkewCooling(unittest.TestCase):
    def test_energy_and_hot_corner(self):
        coarse = compare(2,8)
        fine = compare(4,8)
        self.assertAlmostEqual(coarse["exact_J"],28.627574,places=5)
        self.assertAlmostEqual(coarse["exact_K"],320.485563,places=5)
        self.assertLess(fine["max_imbalance_J"],1e-9)
        self.assertGreater(coarse["space_error_K"],4.)
        self.assertLess(fine["space_error_K"],2.)
        self.assertLess(abs(fine["space_error_J"]),1.)
        self.assertLess(fine["jump_rms_W_m2"],coarse["jump_rms_W_m2"])
        for unit,key in (("K","corner_K"),("J","extracted_J")):
            self.assertAlmostEqual(fine[key]-fine["exact_"+unit],
                                   fine["space_error_"+unit]+fine["time_error_"+unit])
