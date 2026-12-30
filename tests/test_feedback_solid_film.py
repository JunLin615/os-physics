import unittest

import numpy as np

from benchmarks.feedback_solid_film import kernel, scan, solve_mean
from benchmarks.feedback_solid_cosine import mean_rise


class SymmetricFilm(unittest.TestCase):
    def test_uniform_absorption(self):
        for m in (1, 2, 4):
            G = kernel(m, 64)
            np.testing.assert_allclose(G, G.T, atol=1e-12)
            self.assertAlmostEqual(.2*G.sum(axis=1).mean(), mean_rise(.1, 64)["rise_K"])
            self.assertGreater(np.linalg.eigvalsh(G).min(), 0.)

    def test_power_slope(self):
        G = kernel(2, 64)
        state = solve_mean(G, 8., np.full(4, 8.))
        d = np.array(state["temperature_K"])-300.
        a, b = [solve_mean(G, r, d)["incident_W"] for r in (7.9999, 8.0001)]
        self.assertAlmostEqual((b-a)/.0002, state["slope_W_K"], delta=1e-7)

    def test_high_pair(self):
        study = scan(4, 64, np.arange(1., 18.5, .5))
        a, b = study["candidates"]
        for root in (a, b):
            self.assertNotIn("unresolved", root)
            self.assertAlmostEqual(root["incident_W"], 4.)
            self.assertLess(root["symmetry_error_K"], 1e-7)
        self.assertLess(a["slope_W_K"]*b["slope_W_K"], 0.)
        self.assertGreater(b["mean_K"]-a["mean_K"], .2)
