import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_heat import compare


class StripHeat(unittest.TestCase):
    def test_fixed_storage(self):
        adiabatic, = stroke([0.], fixed=True, durations_s=[.001], slope_W_KN=0., fraction=.4)
        self.assertAlmostEqual(adiabatic["storage_J"], .4*adiabatic["shear"]["loss_J"],
                               delta=1e-14)
        self.assertEqual(adiabatic["bath_J"], 0.)
        # Six equal-volume tetrahedra, each has 1/3 J/K and four equal shares.
        count = np.array([6, 2, 2, 2, 2, 2, 2, 6])
        self.assertAlmostEqual(count @ adiabatic["rise_K"]/12, adiabatic["storage_J"],
                               delta=1e-19)
        bath, = stroke([0.], fixed=True, durations_s=[.001], fraction=.4)
        self.assertGreater(bath["bath_J"], 0.)
        self.assertLess(bath["storage_J"], adiabatic["storage_J"])

    def test_no_return_matches_mechanical(self):
        row, = stroke([0.], durations_s=[.001], fraction=0.)
        dry, = stroke([0.])
        self.assertEqual(row["force_N"], dry["force_N"])
        self.assertEqual(max(row["rise_K"]), 0.)
        with self.assertRaises(ValueError):
            stroke([0.], durations_s=[0.])

    def test_feedback(self):
        r = compare()
        self.assertLess(r["worst_defect_J"], 1e-15)
        self.assertLess(r["turn_change_N"][0], -1e-5)
        self.assertTrue(r["pair_exceeded"])
