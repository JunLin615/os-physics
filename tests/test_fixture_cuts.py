import unittest

import numpy as np

from benchmarks.fixture_cuts import quadrature, study
from benchmarks.fixture_curves import patch
from benchmarks.fixture_transfer import basis, L, W


class FixtureCuts(unittest.TestCase):
    def test_diagonal_intersection(self):
        # The active band y>c on the lower triangle has width 1-y.
        c = .27
        v = np.tile(np.array([-1., 0., 1.])-c, (3, 1))
        B, w = patch(v, 5, half_face="lower")
        self.assertAlmostEqual(w.sum(), (1-c)**2/2, places=13)
        self.assertAlmostEqual(w @ (B @ v.ravel()), (1-c)**3/6, places=13)

    def test_p2_edge_bubble(self):
        # Each diagonal midpoint contributes 1/3 of both adjacent triangle
        # areas. This field vanishes on every external edge of the cell.
        grid = np.zeros((3, 5))
        grid[1, 1] = 1.
        _, _, xyz, force = quadrature(grid, "P1", 3, 8)
        self.assertAlmostEqual(force.sum(), 1e3*.002*.004/3, places=14)
        np.testing.assert_allclose(force @ xyz/force.sum(), [.019, .002, 0.], atol=1e-14)

    def test_independent_mesh(self):
        # Constant flux gives one third of each triangle's area to each corner.
        base, area, shoe, force = quadrature(np.ones((5, 9)), "Q2", 3, 6)
        self.assertAlmostEqual(area.sum(), L*W, places=15)
        self.assertAlmostEqual(force.sum(), 1e3*.002*W, places=14)
        loads = basis(shoe, (30, 6, 1), "P1").T @ force
        cell = 1e3*(L/30)*(W/6)
        self.assertAlmostEqual(loads[27], cell/3, places=15)
        self.assertAlmostEqual(loads[30], cell/6, places=15)
        self.assertAlmostEqual(loads[31+28], cell, places=15)
        np.testing.assert_allclose(area @ base, L*W*np.array([L/2, W/2, 0.]), atol=1e-16)

    def test_exchange(self):
        q, p = study()
        for row in (q, p):
            self.assertLess(abs(row["balance_W"]), 1e-12)
            self.assertLess(abs(row["power_error_W"]), 1e-13)
            self.assertLess(max(map(abs, row["moment_error_Wm"])), 1e-14)
            self.assertLess(abs(row["reintegration_W"]), 1e-5)
            self.assertGreater(row["cut_extra_W"], .007)
            self.assertGreater(row["cut_nrad"], 10.)
        self.assertGreater(q["cut_nrad"]-q["sample_nrad"], .1)
        self.assertGreater(q["max_change_K"], .001)
