import unittest

import numpy as np

from benchmarks.stop_hidden import setup
from benchmarks.stop_paths import path, study


class Paths(unittest.TestCase):
    def test_tied_samples(self):
        row = path(np.array([24.e-9]*2), np.zeros((2, 2)), np.array([1., 2.]))
        piece, = row["pieces"]
        self.assertEqual(piece["active"], [0, 1])
        self.assertAlmostEqual(row["impulse_N_s"]/96.e-9, 1.)
        empty = path(np.array([-1.]), np.zeros((1, 1)), np.ones(1))
        self.assertEqual(empty["impulse_N_s"], 0.)

    def test_uniform_limit(self):
        _, exact = setup(1)
        # Two symmetric patches, the same bar compliance and total spring.
        row = path(np.full(2, 1.5e-9), np.full((2, 2), .36/3.5e8), np.full(2, 2.5e8))
        self.assertAlmostEqual(row["impulse_N_s"], exact["impulse_N_s"], places=11)

    def test_corner(self):
        row = study()
        self.assertLess(row["max_sign_defect_m"], 1.e-20)
        self.assertEqual(len(row["pieces"]), 12)
        # Directly re-equilibrated bisection at 10 microseconds.
        self.assertAlmostEqual(row["impulse_N_s"], .3262738068344104, places=9)
        t = 4.375-row["pieces"][-1]["offset_s"][1]
        self.assertTrue(4.092700835 < t < 4.092709749)
