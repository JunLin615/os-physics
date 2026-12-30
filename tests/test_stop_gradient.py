import unittest

import numpy as np

from benchmarks.stop_gradient import partition, study
from benchmarks.stop_footprint import studies


class Gradient(unittest.TestCase):
    def test_hidden_pair(self):
        # d=1/16-(t-1/2)^2, k=2, compliance=0.5 gives unit effective k.
        result = partition(np.array([[-3., 5., -3.]])/16, np.array([[.5]]),
                           np.array([2.]), 1., 1e-6)
        self.assertEqual(result["unresolved"], [])
        self.assertAlmostEqual(result["covered_impulse_N_s"], 1/48)

    def test_uniform(self):
        ref = list(studies(1, 1))[-1]["impulse_N_s"]
        r = study(1, 1, 4.57875e-7, 1e-9)
        self.assertAlmostEqual(r["covered_impulse_N_s"], ref, delta=3e-8)

    def test_diffusion(self):
        r = study(gap_m=440e-9)
        row, = r["intervals"]
        self.assertAlmostEqual(row["end_rise_K"][0], 20/3)
        self.assertEqual(row["pieces"][0]["active"], [])
        self.assertEqual(row["pieces"][-1]["active"], [])
        self.assertEqual(len(row["unresolved"]), 24)
        self.assertTrue(5.73 < r["covered_impulse_N_s"] < 5.74)
        self.assertGreater(r["unresolved_s"], 0.)
        self.assertEqual(study(steps=16, gap_m=440e-9)["covered_impulse_N_s"], 0.)
