import unittest

import numpy as np

from benchmarks.panel_patch import compare, cut, registered, response
from benchmarks.panel_transform import trace
from os_physics.project import run


class Patch(unittest.TestCase):
    def test_projection(self):
        x, w = np.polynomial.legendre.leggauss(40)
        V = np.cos(np.outer(.43+.23*x, np.pi*np.arange(10)))
        V[:, 1:] *= np.sqrt(2)
        np.testing.assert_allclose(cut(10, (.2, .66)), .23*V.T @ (w[:, None]*V), atol=1e-14)

    def test_full_depth_and_failure(self):
        f = response(12, 5, (0., 1.))
        for s in (120., 60+20j):
            self.assertAlmostEqual(f(s), trace(12)(s), places=13)
        with self.assertRaisesRegex(ArithmeticError, "unresolved"):
            response(12, 5, (0., .5), limit=1)(120.)

    def test_reflection_and_depth(self):
        left = compare(12, 8, (0., .5))
        right = compare(12, 8, (.5, 1.))
        flat = compare(12, 1, (0., .5))
        for key in ("switch_K", "final_K"):
            self.assertAlmostEqual(left[key], right[key], places=8)
        self.assertGreater(flat["switch_K"], left["switch_K"]+.005)
        self.assertLess(flat["final_K"], left["final_K"]-.005)

    def test_registered_span(self):
        data = registered(2, 2, (.1, .6))
        out = run(data, "import_loads")
        xyz = np.asarray(out["case"]["structure"]["nodes_m"])
        np.testing.assert_allclose(out["sensor_weights"] @ xyz, [.01, .0075, .0035], atol=1e-14)
