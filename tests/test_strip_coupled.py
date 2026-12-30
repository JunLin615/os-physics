import unittest

from benchmarks.shoe_strip_coupled import compare
from benchmarks.shoe_strip_balance import stroke


class Coupled(unittest.TestCase):
    def test_withdrawal_heat(self):
        r = compare(1)
        self.assertTrue(r["pair_exceeded"])
        self.assertGreater(r["withdrawal_J"], 0.)
        self.assertAlmostEqual(r["opening_J"], r["withdrawal_J"], delta=1e-18)
        self.assertLess(r["peak_defect_J"], 1e-14)
        self.assertLess(r["peak_residual_N"], 1e-10)

    def test_partition(self):
        rows = stroke([0., 0.], fixed=True, level=0, lifts_m=[0., .2e-6],
                      durations_s=[.001]*2, entry=True, ramp=True, fraction=.25)
        self.assertAlmostEqual(rows[1]["input_J"], .25*rows[0]["shear"]["stored_J"],
                               delta=1e-18)
        self.assertEqual(rows[1]["bath_J"], 0.)
