import unittest

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_mixed import compare


class Mixed(unittest.TestCase):
    def test_rigid_rock(self):
        # Two mirrored triangles of area 10 mm² overlap on 5 mm².
        for a, b in ((1, 2), (2, 1)):
            r = compare(a, b, fixed=True)
            for key in ("opened_m2", "entered_m2", "persistent_m2"):
                self.assertAlmostEqual(r[key], 5e-6, delta=1e-18)
            self.assertGreater(r["opening_J"], 0.)
            self.assertGreater(r["closed_J"], 0.)
            self.assertTrue(r["pair_exceeded"])

    def test_rebalance(self):
        r = compare(1, 1)
        self.assertLess(r["peak_residual_N"], 1e-10)
        self.assertGreater(r["cap_margin_N"], 0.)
        self.assertGreater(r["opened_m2"], 0.)
        self.assertGreater(r["entered_m2"], 0.)

    def test_scope(self):
        prior = stroke([0.], fixed=True, ramp=True, entry=True)
        for options in (dict(mu=.3), dict(rock_rad=[]), dict(durations_s=[.001])):
            with self.assertRaises(ValueError):
                stroke([0.], restart=prior, ramp=True, entry=True, **options)
