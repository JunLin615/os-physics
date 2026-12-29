import unittest
from itertools import product

from benchmarks.fixture_joint import Fixture, contrasts, crossing


class Joint(unittest.TestCase):
    def test_mixed_and_partial(self):
        data = {(p, z, b, g): p+2*z+3*b+4*g+5*p*z+6*b*g+7*p*z*b*g
                for p, z, b, g in product(range(2), repeat=4)}
        c = contrasts(data)
        self.assertEqual((c["pz"], c["bg"], c["pzbg"]), (5, 6, 7))
        del data[1, 1, 0, 0]
        c = contrasts(data)
        self.assertIsNone(c["pzbg"])
        self.assertIsNone(c["pz"])
        self.assertEqual(c["bg"], 6)

    def test_uniform_temperature_shift(self):
        f = Fixture(1, 1, 12)
        # Free uniform expansion gives no shoe-normal travel at z=0.
        a, b = [crossing(f, 20., (300.07, 300.13), bath_K=t)
                for t in (299.015, 299.025)]
        self.assertAlmostEqual(b["crossing_K"]-a["crossing_K"], .01, places=7)
