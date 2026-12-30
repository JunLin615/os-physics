import unittest

import numpy as np

from benchmarks.cube_probe import PROBE, heat, series, study


class CubeProbe(unittest.TestCase):
    def test_uniform_closed_form(self):
        # T(z)=q*(L*z-z²/2)/k, z in metres relative to the bottom.
        q = 1e13
        a, b = 20e-9, 40e-9
        expected = q*(b*(a+b)/2-(a*a+a*b+b*b)/6)
        row = series(np.full((2, 4, 4), q), PROBE, (32, 32, 64))
        self.assertLess(abs(row["mean_K"]-expected), row["tail_K"])
        self.assertAlmostEqual(row["mean_K"], expected, delta=1e-9)

    def test_observation_and_hot_box(self):
        data = study(.64, (64, 64, 32))
        probe = data["probe"]
        self.assertLess(abs(probe["mean_K"]-.003958850306)+probe["tail_K"], .0002)
        self.assertGreater(data["hot"]["mean_K"]-data["hot"]["tail_K"], .005)
        for grid in data["grids"]:
            self.assertGreater(grid["probe_K"], .004158850306)
            self.assertAlmostEqual(grid["removed_W"], 1e-9, delta=1e-15)

    def test_sources(self):
        for share in (0., .64, 1.):
            q, f = heat(share)
            self.assertAlmostEqual(q.sum()*(20e-9)**3, 1e-9, delta=1e-21)
            self.assertLessEqual(max(f), 1.)
        with self.assertRaises(ValueError):
            heat(-.01)
