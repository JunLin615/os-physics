from itertools import combinations
import unittest

import numpy as np

from benchmarks.fixture_flux import _tetra, _brick
from benchmarks.fixture_local import _sample, compare
from benchmarks.fixture_transfer import _mechanical, GAP


class FixtureLocal(unittest.TestCase):
    point = np.array([.01923, .00271, .00041])
    counts = (10, 2, 1)

    def test_free_gradient_and_shear(self):
        g = np.array([5., -7., 18.])

        def motion(x):
            # Compatible dilation alpha * (g dot x) plus a simple shear.
            u = 2e-5*((x @ g)[:, None]*x - .5*(x*x).sum(axis=1)[:, None]*g)
            u[:, 0] += 1e-6*x[:, 2]
            return u

        for method, grid in (("P1", _tetra), ("Q2", _brick)):
            x = grid(self.counts, 3)[0]
            trace = dict(displacement_m=motion(x))
            if method == "P1":
                pairs = np.array(list(combinations(range(len(x)), 2)))
                trace.update(mid_edges=pairs[:, ::-1], mid_displacement_m=motion(x[pairs].mean(axis=1)))
            out = _sample(self.point, self.counts, method, x @ g, trace)
            np.testing.assert_allclose(out["gradient_K_m"], g)
            self.assertAlmostEqual(out["delta_K"], self.point @ g)
            expected = np.zeros((3, 3))
            expected[0, 2] = expected[2, 0] = 28e3*(1-.002*(self.point @ g))
            np.testing.assert_allclose(out["stress_Pa"], expected, atol=1e-7)

    def test_constrained_and_interfaces(self):
        x = _brick(self.counts, 3)[0]
        delta = 1000*x[:, 0]**2
        edge, row = compare([[.002, .001, .001], self.point], "Q2", self.counts,
                            delta, self.counts, delta, dict(displacement_m=np.zeros_like(x)))
        self.assertIn("thermal_unresolved", edge)
        self.assertIn("mechanical_unresolved", edge)
        np.testing.assert_allclose(row["thermal"]["gradient_K_m"], [2000*self.point[0], 0, 0],
                                   atol=1e-12)
        theta = 1000*self.point[0]**2
        np.testing.assert_allclose(row["mechanical"]["stress_Pa"],
                                   -2.8e6*(1-.002*theta)*theta*np.eye(3))
        with self.assertRaisesRegex(ValueError, "tetrahedral"):
            _sample(np.array([.001, .002, .001]), self.counts, "P1", delta)

    def test_solved_uniform_expansion(self):
        settings = dict(plane=1, layers=1, gap_nm=GAP)
        for method, grid in (("P1", _tetra), ("Q2", _brick)):
            trace = {}
            delta = np.full(len(grid(self.counts, 3)[0]), .1)
            _mechanical(method, delta, settings, 1, trace=trace)
            row = _sample(self.point, self.counts, method, delta, trace)
            np.testing.assert_allclose(row["stress_Pa"], 0., atol=1e-4)
