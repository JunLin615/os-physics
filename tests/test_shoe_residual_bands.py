from fractions import Fraction as F
import unittest

from benchmarks.shoe_residual_bands import BETA, FOLD, native, study


class Stopping(unittest.TestCase):
    def test_coalescence(self):
        at = study()
        self.assertEqual(at["warm_roots"], 1)
        current, = at["accepted"]
        self.assertGreater(current["width_Pa"][0], 573.)
        self.assertEqual(study(FOLD, 0)["accepted"][0]["width_Pa"], [0., 0.])
        self.assertEqual(len(study(1)["accepted"]), 2)
        self.assertEqual(study(F(1, 4))["accepted"], [])

    def test_accepted_without_warm_root(self):
        t = FOLD-F(1, 10**10)
        p = 5*BETA
        residual = BETA*(20*p/(2_000_000/t+p)-5)-p
        self.assertTrue(-F(1, 100) < residual < 0)
        self.assertEqual(study(t)["warm_roots"], 0)
        self.assertEqual(study(t, F(1, 10000))["accepted"], [])
        self.assertEqual(native(t, .01)["iterations"], 1)
        self.assertEqual(study(FOLD+F(1, 10**10))["warm_roots"], 2)
