import unittest

from benchmarks.fixture_gradient import brick
from benchmarks.fixture_hex import Fixture
from benchmarks.fixture_patch import case, summarize


class FixtureGradient(unittest.TestCase):
    def test_uniform_loaded_limit(self):
        # At uniform 300.1 K and slope -0.2/K, E is exactly 68.6 GPa.
        options = dict(bath_K=300.1, rest_nm=[40., 40., 40.])
        expected = Fixture(layers=1, order=12, modulus_GPa=68.6).solve(
            curve_order=12, **options)
        actual = brick(-.2, layers=1, **options)
        self.assertGreater(actual["compression_N"], .001)
        for key in ("compression_N", "tilt_rad"):
            self.assertAlmostEqual(actual[key]/expected[key], 1., places=7)

    def test_uncoupled_profile(self):
        # With pressure feedback off, q/A = 1.1/(.004/100+1/2500).
        row = brick(-.002, layers=1, slope=0., bath_K=299.)
        self.assertAlmostEqual(row["total_W"], .4, places=10)
        self.assertAlmostEqual(row["temperature_range_K"][0], 300., places=10)
        self.assertAlmostEqual(row["temperature_range_K"][1], 300.1, places=10)

    def test_coupled_change(self):
        shifts = []
        for method in (brick, summarize):
            options = dict(layers=1, gap_nm=17.21, bath_K=299.02)
            base = method(modulus_slope_per_K=0., **options)
            result = method(modulus_slope_per_K=-.002, **options)
            shifts.append((result["tilt_rad"]-base["tilt_rad"])*1e9)
        self.assertGreater(shifts[0], .003)
        self.assertAlmostEqual(*shifts, delta=.001)

    def test_failed_iterate_and_range(self):
        with self.assertRaisesRegex(ArithmeticError, "unresolved"):
            brick(-.002, layers=1, max_updates=1)
        with self.assertRaisesRegex(ValueError, "299"):
            brick(-.002, layers=1, top_K=302., bath_K=302.)
        for method in (brick, case):
            with self.assertRaises(ValueError):
                method(modulus_slope_per_K=-1.)
