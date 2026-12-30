import unittest

import numpy as np

from benchmarks.feedback_solid import L
from benchmarks.feedback_solid_moving_odd import basis, scan
from benchmarks.feedback_solid_dual_clip import paired, search, symmetric_prism


class MovingOdd(unittest.TestCase):
    def test_decomposition(self):
        x = np.array([[0., L, 0.], [L, 0., 0.], [L/2, L/2, 0.]])
        center, even, odd = basis(x)
        self.assertEqual(center, 2)
        np.testing.assert_allclose(even @ even.T+odd @ odd.T, np.eye(3), atol=1e-15)
        np.testing.assert_allclose(odd[[1, 0, 2]], -odd)
        with self.assertRaises(ValueError):
            basis(x[1:])

    def test_independent_restart(self):
        out = scan(4, 4, 3, rises=(10., 0.))
        state, bad = out["rows"]
        self.assertIn("unresolved", bad)
        self.assertGreater(state["minimum_singular"], .9)
        self.assertLess(state["leakage"], 1e-7)
        case = symmetric_prism(4, 4)
        T = np.full(len(case["structure"]["nodes_m"]), 300.)
        T[out["active_nodes"]] += state["active_rise_K"]
        check = search(4, 4, 3, state["incident_W"], (), case=case,
                       lighting=paired(case), nodal_seeds=[T])
        row, = check["trials"]
        self.assertLess(row["frozen_residual_W"], 1e-10)
        self.assertAlmostEqual(row["peak_K"], 310., places=6)
