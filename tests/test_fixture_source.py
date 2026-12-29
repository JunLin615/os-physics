from itertools import combinations
import unittest

import numpy as np

from benchmarks.fixture_cross import PATH
from benchmarks.fixture_feedback import _reflected_path
from benchmarks.fixture_source import stations, study
from benchmarks.fixture_transfer import SIZE, mesh


class FixtureSource(unittest.TestCase):
    def test_load_and_balance(self):
        power = 2.e-4
        row = next(study(1, 1, mechanical_layers=1, heater_W=power))
        x, y, _ = SIZE
        self.assertNotIn("unresolved", row)
        for key in ("uniform", "gradient"):
            data = row[key]
            self.assertAlmostEqual(data["heater_W"], power, places=16)
            np.testing.assert_allclose(data["heater_moment_Wm"],
                                       power*np.array([2*x/3, y/2, 0]), rtol=1e-13)
            self.assertLess(abs(data["history"][-1]["balance_W"]), 1e-9)
            samples = data["path"]["samples"]
            self.assertEqual(len(samples), 56)
            self.assertEqual(len(data["source_delta_K"]), 56)
            for sample in samples:
                self.assertEqual(np.shape(sample["stress_Pa"]), (3, 3))
        self.assertLess(row["gradient_minus_uniform"]["max_abs_delta_K"], 2e-9)

    def test_reflected_shear(self):
        # u_x = c z, all remaining components zero. A missing sign change
        # in the reflected tensor would give a negative bench shear.
        counts = (1, 1, 1)
        xyz = np.array(mesh(counts, SIZE, "bench")["nodes_m"])
        edges = np.array(list(combinations(range(8), 2)))
        slope = 1e-6
        u = xyz[:, 2, None]*[slope, 0., 0.]
        motion = dict(displacement_m=u, mid_edges=edges, trilinear=True,
                      mid_displacement_m=u[edges].mean(axis=1))
        probes, weights = stations()
        self.assertAlmostEqual(weights.sum(), 1.)
        np.testing.assert_allclose(weights @ probes, np.reshape(PATH, (2, 3)).mean(axis=0))
        path = _reflected_path(PATH, counts, np.zeros(8), motion, np.vstack([probes, SIZE]))
        self.assertIn("unresolved", path["samples"][-1])
        for point, sample in zip(probes, path["samples"]):
            self.assertAlmostEqual(sample["stress_Pa"][0][2], 28e9*slope)
            np.testing.assert_allclose(sample["displacement_m"], [slope*point[2], 0., 0.])

    def test_exhausted_and_invalid(self):
        row = next(study(1, 1, mechanical_layers=1, max_steps=1))
        self.assertIn("unresolved", row)
        for key in ("uniform", "gradient"):
            self.assertEqual(len(row[key]["history"]), 1)
            self.assertNotIn("path", row[key])
        for power in (-1., np.nan, np.inf):
            with self.assertRaises(ValueError):
                next(study(heater_W=power))
