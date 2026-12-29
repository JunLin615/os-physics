import unittest

from benchmarks.fixture_hex import Fixture


class BrickFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = Fixture()

    def test_uniform_heating(self):
        data = self.model.solve(bath_K=300.1)
        self.assertLess(abs(data["tilt_rad"]), 1e-15)
        self.assertEqual(data["compression_N"], 0.)
        self.assertLess(abs(data["total_W"]), 1e-12)

    def test_linear_profile(self):
        # 25 K/m through the 4 mm plate. The Robin face is at 300 K.
        for options in [dict(slope=0.), dict(gap_nm=1000.)]:
            data = self.model.solve(bath_K=299., **options)
            self.assertAlmostEqual(data["total_W"], .4, places=10)
            self.assertAlmostEqual(data["shoe_W"], .04, places=10)
            self.assertEqual(data["compression_N"] > 0, "slope" in options)

    def test_coupled_similarity(self):
        # Double the thermal offsets, gap and hence pressure, preserving h.
        a = self.model.solve()
        b = self.model.solve(gap_nm=34.46, bath_K=298.04, top_K=300.2, slope=.2)
        for key in ("compression_N", "tilt_rad", "shoe_W", "total_W"):
            self.assertGreater(a[key], 0.)
            self.assertAlmostEqual(b[key]/a[key], 2., places=7)
        self.assertLess(abs(a["balance_W"]), 1e-10)
        self.assertLess(abs(a["net_N"]), 1e-10)
        self.assertGreater(a["shoe_W"], .04)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            Fixture(order=2)
        with self.assertRaises(ValueError):
            self.model.solve(gap_nm=float("nan"))
