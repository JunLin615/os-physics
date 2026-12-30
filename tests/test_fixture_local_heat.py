import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import heat, temporal_robin, moving_robin
from benchmarks.fixture_transfer import SIZE, mesh


class LocalHeat(unittest.TestCase):
    def test_nonmatching(self):
        counts = (20, 4, 1)
        xyz = np.asarray(mesh(counts, SIZE, "bench")["nodes_m"])
        theta = xyz[:, 1]/SIZE[1]-.5
        x, y = np.meshgrid(np.linspace(0, 1, 7), np.linspace(0, 1, 13), indexing="ij")
        p = x*x+y
        a, b = temporal_robin(p, p, 0.*p, 1., counts, 5)
        row = heat(p, p, 0.*p, theta, theta, counts, 1., 0, local=True, moments=True)
        ids = row["node_ids"]
        lo, hi = np.array(row["nodal_J"]).T
        exact = ((a+b) @ theta)[ids]
        self.assertLess(min(exact), 0.)
        self.assertGreater(max(exact), 0.)
        for load in (lo, hi):
            np.testing.assert_allclose(load, exact, atol=1.e-17)
            np.testing.assert_allclose(load @ (xyz[ids, :2]-[.018, 0.]),
                                       np.array(row["moment_Jm"])[:, 0], atol=1.e-18)

    def test_hidden_pulse(self):
        counts = (10, 2, 1)
        theta = np.asarray(mesh(counts, SIZE, "bench")["nodes_m"])[:, 1]/SIZE[1]-.5
        p = np.ones((3, 5))
        a, b = moving_robin(-3*p, -3*p, 16*p, 1., counts, 2)
        self.assertEqual(a.nnz+b.nnz, 0)
        row = heat(-3*p, -3*p, 16*p, theta, theta, counts, 1., 3, local=True)
        self.assertAlmostEqual(row["lower_J"], 0., places=16)
        self.assertAlmostEqual(row["upper_J"], 0., places=16)
        lo, hi = np.array(row["nodal_J"]).T
        self.assertTrue(np.all(lo*hi > 0.))
        np.testing.assert_allclose(lo, np.array([-5, -3, 2, -2, 3, 5])/45000)
        self.assertEqual(row["inverted_ids"], np.array(row["node_ids"])[lo > hi].tolist())

    def test_mixed(self):
        counts = (10, 2, 1)
        theta = np.ones(66)
        x = np.linspace(0, 1, 3)[:, None]*np.ones((1, 5))
        p = np.ones_like(x)
        a, b = temporal_robin(x, x-1., -p, 1., counts, 5)
        widths = []
        for depth in (0, 3):
            row = heat(x, x-1., -p, theta, theta, counts, 1., depth, local=True)
            lo, hi = np.array(row["nodal_J"]).T
            exact = ((a+b) @ theta)[row["node_ids"]]
            self.assertTrue(np.all((lo <= exact) & (exact <= hi)))
            widths.append(sum(hi-lo))
        self.assertLess(widths[1], widths[0])

    def test_live(self):
        from benchmarks.fixture_live import study, transient
        run = study("P1", trilinear=True, depth=0, include_temperature=True)
        row = transient(run, 1, 6.e-6, density=2700., heat_depth=4, heat_space_order=4,
                        local_heat=True)
        local = row["history"][1]["shoe_heat"]
        self.assertTrue(local["moving_outside_ids"])
        self.assertAlmostEqual(sum(local["moving_nodal_J"]), row["moving_heat_J"], places=20)
