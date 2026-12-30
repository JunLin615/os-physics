import unittest

import numpy as np

from benchmarks.fixture_cooling import study
from benchmarks.fixture_cuts import quadrature
from benchmarks.fixture_feedback import _shoe_readout, study as feedback, shoe_projection
from benchmarks.fixture_transfer import SIZE, basis, mesh


class ShoeProjection(unittest.TestCase):
    def test_hinge_and_virtual_work(self):
        thermal, solid = (20, 4, 1), (10, 2, 1)
        xyz, nodes = (np.array(mesh(shape, SIZE, "bench")["nodes_m"])
                      for shape in (thermal, solid))
        base, area, _, _ = quadrature(-np.ones((3, 5)), "P1", 2, 12)
        P = shoe_projection(base, area, basis(base, thermal, "P1"), solid, nodes)
        points = np.array([[.018, .001, 0], [.019, .002, 0], [.020, .008, 0]])
        G = _shoe_readout(points, solid, P)
        # On a single Q1 cell, projecting |u-1/2| gives its constant mean.
        field = np.abs((xyz[:, 0]-.019)/.002)
        np.testing.assert_allclose(G @ field, .25, atol=1e-14)
        np.testing.assert_allclose(G @ xyz, points, atol=1e-15)
        np.testing.assert_allclose(G @ np.ones(len(xyz)), 1.)
        q = np.array([0., 0., 1.])
        loads = G.T @ q
        self.assertLess(min(loads), -1.e-3)
        self.assertAlmostEqual(loads @ field, q @ (G @ field))
        self.assertAlmostEqual(loads.sum(), 1.)

    def test_projected_pair(self):
        args = dict(thermal_plane=2, thermal_layers=1, mechanical_plane=1,
                    mechanical_layers=1, mechanical_cooling=True, adjoint=True,
                    project_shoe=True)
        result = study(**args)
        self.assertLess(result["gradient_minus_uniform"]["max_abs_delta_K"], 2e-9)
        for label in ("uniform", "gradient"):
            run = result[label]
            self.assertEqual(run["extra_temperature"], "projected Q1")
            self.assertLess(abs(run["history"][-1]["balance_W"]), 1e-9)
            frozen = run["frozen"]["adjoint"]
            self.assertGreater(frozen["loaded_nodes"], 6)
            self.assertLess(abs(frozen["power_error_W"]), 1.e-14)
            np.testing.assert_allclose(frozen["moment_error_Wm"], 0., atol=1e-15)

    def test_requires_adjoint(self):
        with self.assertRaises(ValueError):
            feedback(method="P1", trilinear=True, mechanical_cooling=True, project_shoe=True)
