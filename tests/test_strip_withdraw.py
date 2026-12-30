import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_withdraw import compare


class Withdraw(unittest.TestCase):
    def test_return_while_open(self):
        plain, shifted = [compare(x, steps=1, divisions=1, dry_return=True) for x in (0., .2e-6)]
        np.testing.assert_allclose(plain["final_N"], shifted["final_N"], atol=1e-9, rtol=0.)
        self.assertEqual(plain["exposure"]["exposed_N"], [0., 0.])
        self.assertGreater(shifted["exposure"]["exposed_N"][0], 0.)
        self.assertTrue(plain["exposure"]["exceeded"])

    def test_same_commands_different_history(self):
        dry, wet = [compare(steps=1, divisions=1, dry_return=value) for value in (True, False)]
        self.assertGreater(wet["final_N"][1]-dry["final_N"][1], .2)
        self.assertGreater(wet["return_J"], dry["return_J"])
        for r in (dry, wet):
            self.assertLess(r["peak_residual_N"], 1e-10)
            self.assertAlmostEqual(-r["final_N"][0], r["exposure"]["compression_N"])
            self.assertEqual(r["withdrawal_J"], 0.)

    def test_missing_lift(self):
        with self.assertRaisesRegex(ValueError, "lift"):
            stroke([0., 0.], lifts_m=[0.])
