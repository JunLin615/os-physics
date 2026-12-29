import unittest

from benchmarks.fixture_expansion import shift
from benchmarks.fixture_hex import Fixture


class Expansion(unittest.TestCase):
    def test_shift_identity(self):
        # With no contact, the thermal field shifts uniformly. A common shift
        # d adds a uniform strain plus slope*d*(T-300) to the local free strain.
        f = Fixture(alpha_slope_per_K2=2e-7)
        uniform = f.solve(top_K=302., bath_K=302.)
        self.assertLess(abs(uniform["tilt_rad"]), 1e-15)
        self.assertEqual(uniform["compression_N"], 0.)
        def tilt(model, d):
            r = model.solve(top_K=300.1+d, bath_K=299.+d, gap_nm=1000.)
            self.assertEqual(r["compression_N"], 0.)
            return r["tilt_rad"]
        self.assertAlmostEqual(tilt(f,2.)-tilt(f,0.), .02*tilt(Fixture(),0.), delta=1e-15)

    def test_pressure_feedback(self):
        f = Fixture(alpha_slope_per_K2=2e-8)
        r = f.solve(curve_order=8)
        self.assertGreater(r["compression_N"], 0.)
        self.assertLess(abs(r["net_N"]), 1e-10)
        self.assertLess(abs(r["balance_W"]), 1e-10)
        tangent = f.solve(tangent=True)["top_nrad_per_K"]
        upper, lower = (f.solve(top_K=300.1+dt)["tilt_rad"] for dt in (1e-6,-1e-6))
        self.assertAlmostEqual(tangent, 1e9*(upper-lower)/2e-6, delta=.001)
        with self.assertRaises(ValueError):
            Fixture(alpha_slope_per_K2=float("nan"))

    def test_threshold(self):
        self.assertAlmostEqual(shift()["excess_shift_K"], -.00107794, places=7)
