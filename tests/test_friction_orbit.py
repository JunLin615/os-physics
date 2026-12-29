import unittest
from benchmarks.friction_orbit import compare


class FrictionOrbit(unittest.TestCase):
    def test_turning(self):
        coarse, fine = map(compare, (8, 16))
        for result in (coarse, fine):
            self.assertAlmostEqual(result["deposited_J"], .5*result["work_J"], places=15)
            self.assertAlmostEqual(result["elastic_J"], 4.5e-6, places=15)
        self.assertLess(fine["final_anchor_error_m"], .6*coarse["final_anchor_error_m"])
        self.assertLess(abs(fine["error_J"]), .6*abs(coarse["error_J"]))
