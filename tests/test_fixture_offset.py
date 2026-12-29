import unittest

from benchmarks.fixture_hex import Fixture
from benchmarks.fixture_patch import case


class PadOffset(unittest.TestCase):
    def test_translation(self):
        f = Fixture(alpha_slope_per_K2=2e-8)
        a = f.solve(gap_nm=17.21, curve_order=8)
        b = f.solve(gap_nm=17.71, curve_order=8, rest_nm=[.5]*3)
        self.assertGreater(a["compression_N"], 0.)
        self.assertAlmostEqual(a["tilt_rad"], b["tilt_rad"], delta=1e-15)
        self.assertAlmostEqual(a["compression_N"], b["compression_N"], delta=1e-10)
        self.assertAlmostEqual(a["total_W"], b["total_W"], delta=1e-10)
        self.assertLess(abs(b["net_N"]), 1e-10)
        with self.assertRaises(ValueError):
            f.solve(rest_nm=[1.,2.])

    def test_differential(self):
        f = Fixture(1,2,12)
        low, high = [f.solve(gap_nm=17.21, rest_nm=[0,d,0], curve_order=12)
                     for d in (-.01,.01)]
        self.assertLess(low["tilt_rad"], 20e-9)
        self.assertGreater(high["tilt_rad"], 20e-9)
        anchors = case(rest_nm=[0,-.01,0])["model"]["anchors"]
        self.assertAlmostEqual(anchors["pad2"]["stop"]["rest_m"], -1e-11, delta=1e-24)
        self.assertNotIn("rest_m", anchors["shoe"]["stop"])
