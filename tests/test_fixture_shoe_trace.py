import unittest

import numpy as np

from benchmarks.fixture_feedback import _shoe_readout, study, trace_basis
from benchmarks.fixture_transfer import SIZE, basis, mesh


class IndependentTrace(unittest.TestCase):
    def test_positive_even_without_shared_nodes(self):
        thermal = (20, 4, 2)
        xyz = np.array(mesh(thermal, SIZE, "bench")["nodes_m"])
        shape, transfer = trace_basis(thermal, 3)
        points = np.array([[.01825, .0001, 0], [.01937, .00191, 0], [.020, .008, 0]])
        G = _shoe_readout(points, shape, transfer)
        self.assertGreaterEqual(G.min(), 0.)
        np.testing.assert_allclose(G @ xyz, points, atol=1.e-15)
        np.testing.assert_allclose(G @ np.ones(len(xyz)), 1.)
        loads = G.T @ np.array([1., 2., 3.])
        self.assertAlmostEqual(loads.sum(), 6.)
        self.assertGreaterEqual(loads.min(), 0.)

    def test_exact_nested_support(self):
        for n in (1, 2, 4):
            shape, transfer = trace_basis((40, 8, 8), n)
            self.assertEqual(transfer.nnz, (shape[0]+1)*(shape[1]+1))
            np.testing.assert_array_equal(transfer.data, 1.)

    def test_corner_equivalence(self):
        thermal, solid = (20, 4, 2), (10, 2, 1)
        points = np.array([[.01828, .00049, 0], [.0192, .00401, 0]])
        direct = _shoe_readout(points, solid, basis(mesh(solid, SIZE, "bench")["nodes_m"],
                                                    thermal, "P1"))
        independent = _shoe_readout(points, *trace_basis(thermal, 1))
        np.testing.assert_allclose(direct.toarray(), independent.toarray(), atol=1.e-14)

    def test_feedback(self):
        params = dict(method="P1", plane=2, trilinear=True, mechanical_cooling=True,
                      adjoint=True, heater_W=1.e-5)
        row = study(**params, trace_plane=2)
        self.assertNotIn("unresolved", row)
        self.assertEqual(row["trace_cells"], (20, 4))
        self.assertEqual(row["extra_temperature"], "independent Q1")
        form = row["frozen"]["adjoint"]
        self.assertGreater(form["loaded_nodes"], 6)
        self.assertEqual(form["negative_W"], 0.)
        self.assertLess(abs(form["power_error_W"]), 1.e-14)
        np.testing.assert_allclose(form["moment_error_Wm"], 0., atol=1.e-15)
        for flags in (dict(trace_plane=True), dict(trace_plane=0),
                      dict(trace_plane=1, project_shoe=True)):
            with self.assertRaises(ValueError):
                study(**params, **flags)
