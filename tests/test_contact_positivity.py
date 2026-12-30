import unittest

import numpy as np
from scipy.sparse import coo_matrix

from os_physics.contact_heat import positivity


class Positivity(unittest.TestCase):
    def test_conditions(self):
        left = np.array([[2., -1.], [-1., 3.]])
        right = np.array([[1., 2.], [0., 1.]])
        self.assertTrue(positivity(left, right)["sufficient"])
        self.assertTrue((np.linalg.solve(left, right) >= 0.).all())
        self.assertFalse(positivity(right, right)["sufficient"])
        self.assertFalse(positivity(left, left)["sufficient"])
        self.assertFalse(positivity(left-np.eye(2), right)["sufficient"])
        # The test is only sufficient. A positive update may fail it.
        self.assertFalse(positivity([[2., 1.], [1., 2.]], [[2., 1.], [1., 2.]])["sufficient"])

    def test_assembly(self):
        a = coo_matrix(([2., -.5, .25, 1.], ([0, 0, 0, 1], [0, 1, 1, 1])))
        self.assertTrue(positivity(a, np.eye(2))["sufficient"])
        self.assertEqual(a.nnz, 4)
        for bad in (np.zeros((2, 3)), np.eye(3), np.eye(2)*1j, [[np.nan, 0.], [0., 0.]]):
            with self.assertRaises(ValueError):
                positivity(a, bad)

    def test_edges(self):
        from os_physics import assembly, mesh
        from os_physics.contact_heat import axial_conduction

        for mirror in ("", "xz"):
            g = mesh.solve([2, 1, 2], [.02, .01, .01], "shoe", mirror_axes=mirror,
                           axis_fractions=None if mirror else {"x": [0., .99, 1.]})
            x = np.asarray(g["nodes_m"])
            cells = np.asarray(g["tetrahedra"])
            ref = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]))[0]
            h = axial_conduction(x, cells, 10.)
            np.testing.assert_allclose(h.toarray(), ref.toarray(), atol=1e-14, rtol=1e-13)
            np.testing.assert_allclose(h @ np.ones(len(x)), 0., atol=1e-14)
            self.assertTrue(positivity(h+np.eye(len(x)), np.eye(len(x)))["sufficient"])
            # Linear field energy equals k times volume times squared gradient.
            u = x @ [2., 3., -1.]
            self.assertAlmostEqual(u @ (h @ u), 10.*2e-6*14., delta=1e-16)
        x[0] += 1e-6
        with self.assertRaises(ValueError):
            axial_conduction(x, cells, 10.)
