import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.panel_bead_tensor import system
from benchmarks.panel_sink import compare, network


class RearFilm(unittest.TestCase):
    def test_uniform_rise_and_dc_reduction(self):
        for shield in (True, False):
            M, K, q = network(2, 3, 1750., .002, shield)
            np.testing.assert_allclose(M.sum(), 1+.002+.005*.41)
            self.assertAlmostEqual(K.sum(), .175+.02+(.06 if shield else .1))
            self.assertAlmostEqual(q.sum(), 0.)
            keep = np.arange(len(q)) != len(q)-2
            base, static, source = network(2, 3, 1750., 0., shield)
            np.testing.assert_allclose(M[np.ix_(keep, keep)], base)
            np.testing.assert_allclose(q[keep], source)
            g = K[keep, -2]
            np.testing.assert_allclose(K[np.ix_(keep, keep)]-np.outer(g, g)/K[-2, -2], static)
            for a, b in zip((base, static, source), system(2, 3, 1e4, .01, shield)):
                np.testing.assert_allclose(a[7:, 7:] if a.ndim == 2 else a[7:], b)

    def test_deferred_rear_response(self):
        M, K, q = network(3, 4, 1000., .002)
        A = -np.linalg.solve(M, K)
        step = expm(.1*A)
        switch = (np.eye(len(q))-step) @ np.linalg.solve(K, q)
        row = compare(3, 4)
        self.assertAlmostEqual(row["switch_K"], switch[-1])
        self.assertAlmostEqual(row["final_K"], (step @ switch)[-1])
        self.assertAlmostEqual(row["late_K"], (expm(4.9*A) @ switch)[-1])
        self.assertGreater(compare(3, 4, 0.)["late_K"], row["late_K"])

    def test_wire_mass_and_limits(self):
        self.assertLess(compare(5, 10)["hot_s"][1], compare(5, 10, wire=0.)["hot_s"][0])
        for sink, wire in ((-1., 0.), (np.inf, .002), (0., -1.), (1., np.nan)):
            with self.assertRaises(ValueError):
                network(1, 1, sink, wire)
