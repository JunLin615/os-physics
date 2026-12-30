import unittest

import numpy as np

from benchmarks.panel_axial import axial, compare, projection, structure
from benchmarks.panel_bending import divergence
from benchmarks.panel_depth import dual_model
from benchmarks.panel_section import rule


class Axial(unittest.TestCase):
    def test_rear_and_interior(self):
        x = np.linspace(0., 1., 9)[:, None]
        u = np.array([.2, 3.+4j, 27.+30j])
        def X(x):
            return np.cosh(u*x)+np.sinh(u*x)/u
        np.testing.assert_allclose(axial(u, x), X(x)/X(1.), rtol=1e-13)
        self.assertEqual(axial(1000., 1.), 1.)
        self.assertEqual(axial(1000., 0.), 0.)

    def test_volume_quadrature(self):
        model = dual_model(2, 2, axis=2, mirror_depth=True)
        idx, div, scale = divergence(model)
        def temp(x, y, z):
            return (1+x*x)*(1+y*y)*z*z
        bary, w = rule(7)
        xyz = np.asarray(model["nodes_m"])[idx]/.01
        points = np.einsum("qi,nij->jnq", bary, xyz)
        expected = scale @ (((div @ bary.T)*temp(*points)) @ w)
        self.assertGreater(abs(expected), 1e-8)
        for degree in (2, 3):
            nodes, weights = structure(2, 2, degree)
            self.assertAlmostEqual(weights @ temp(*nodes.T), expected, delta=1e-18)

    def test_reflection_and_constant_depth(self):
        for degree in (0, 2):
            low, high, center = [compare(2, 2, 8, 4, v, degree=degree)["mean_difference_rad"]
                                 for v in ((0., .5), (.5, 1.), (.25, .75))]
            self.assertGreater(low[0], 1e-9)
            np.testing.assert_allclose(np.add(low, high), 0., atol=1e-16)
            np.testing.assert_allclose(center, 0., atol=1e-16)
            project = projection(*structure(2, 2, degree), 3, 1)
            self.assertLess(abs(project(np.ones((3, 1)), np.ones((3, 1)))), 1e-18)
