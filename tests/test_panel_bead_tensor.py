import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.panel_bead_tensor import contact, compare, system
from benchmarks.panel_robin import compare as passive


class TensorProbe(unittest.TestCase):
    def test_cut_moments(self):
        for n in (1, 3, 20):
            x = np.linspace(0., 1., 2*n+1)
            A = contact(n)
            np.testing.assert_allclose(A.sum(axis=1), 0., atol=1e-15)
            self.assertGreater(np.linalg.eigvalsh(A)[0], -1e-14)
            for i in (0, 1, 2):
                v = np.r_[x**i, 0.]
                self.assertAlmostEqual(v @ A @ v, (.95**(2*i+1)-.55**(2*i+1))/(2*i+1))

    def test_augmented_exponential(self):
        M, K, q = system(2, 3, 2000., .03)
        steady = np.linalg.solve(K, q)
        P = expm(-.1*np.linalg.solve(M, K))
        switch = steady-P @ steady
        row = compare(2, 3, 2000., .03)
        self.assertAlmostEqual(row["switch_rise_K"], switch[-1])
        self.assertAlmostEqual(row["final_rise_K"], (P @ switch)[-1])

    def test_weak_loading(self):
        zero = passive(6, method="quadratic")
        small = compare(6, 6, .001)
        self.assertAlmostEqual(small["switch_rise_K"], zero["intervals"][0]["end_rise_K"])
        self.assertAlmostEqual(small["final_rise_K"], zero["intervals"][1]["end_rise_K"])
        self.assertLess(compare(6, 6, 10000.)["hot_s"][1], small["hot_s"][0]-.005)
