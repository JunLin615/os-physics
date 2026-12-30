import unittest

import numpy as np

from benchmarks.replay_gap_rebalance import study
from os_physics.contact_range import contact_matrix


class ContactMatrix(unittest.TestCase):
    def test_consistent_mass(self):
        mass = contact_matrix([1]*6, depth=4)
        np.testing.assert_allclose(mass.sum(axis=0), [0, 0, 0, 1/3, 1/3, 1/3], atol=2.e-15)
        self.assertAlmostEqual(mass[0, 0], 1/30)
        self.assertAlmostEqual(mass[4, 4], 8/45)

    def test_hidden_disk_and_tangent_line(self):
        excess = np.array([-7, -39, -39, -7, -7, -7])
        mass = contact_matrix(excess, depth=8)
        self.assertAlmostEqual(mass.sum(), np.pi/32, delta=1.e-4)
        self.assertAlmostEqual((mass @ excess).sum(), np.pi/64, delta=2.e-6)
        half = np.array([0, 1, 0, .5, 0, .5])-.5
        mass = contact_matrix(half, depth=1)
        self.assertAlmostEqual(mass.sum(), .25)
        self.assertAlmostEqual(half @ mass @ half, 1/96)

    def test_rebalanced_coupon(self):
        result = study(2)["rebalanced"]
        self.assertTrue(result["within"])
        self.assertGreater(result["history"][0]["residual_N"], 1.e-4)
        self.assertAlmostEqual(result["history"][-1]["compression_N"], 17.42972560, places=6)

    def test_retain_limit(self):
        result = study(0, depth=1, tolerance_N=1.e-25)["rebalanced"]
        self.assertFalse(result["within"])
        self.assertEqual(len(result["history"]), 65)
