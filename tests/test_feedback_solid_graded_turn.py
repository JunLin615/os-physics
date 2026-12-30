import unittest

import numpy as np

from benchmarks.feedback_solid_paired_turn import L, graded_prism, symmetric_prism, study


class GradedTurn(unittest.TestCase):
    def test_geometry_and_mirror(self):
        self.assertEqual(graded_prism(6, 4, 1., 1.), symmetric_prism(6, 4))
        base = np.asarray(symmetric_prism(6, 4)["structure"]["nodes_m"])
        for a, b, axis in ((1., 2., slice(0, 2)), (1.5, 1., 2)):
            x = np.asarray(graded_prism(6, 4, a, b)["structure"]["nodes_m"])
            np.testing.assert_array_equal(x[:, axis], base[:, axis])
        model = graded_prism(6, 4, 1.5, 2.)
        body = model["structure"]
        x = np.asarray(body["nodes_m"])
        nodes = set(map(tuple, x))
        self.assertEqual(nodes, set(map(tuple, x[:, [1, 0, 2]])))
        cells = np.array(body["tetrahedra"])
        volumes = np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]])/6
        self.assertAlmostEqual(volumes.sum()/L**3, .5)
        self.assertAlmostEqual(np.unique(x[:, 2])[1]/L, 1/16)
        self.assertTrue(np.all(x[:, 0]+x[:, 1] <= L*(1+1e-15)))
        with self.assertRaises(ValueError):
            graded_prism(6, 4, 200., 2.)

    def test_vertical_pair(self):
        result = study(4, 2, 3, rise=10., vertical=1.5)
        self.assertNotIn("unresolved", result)
        self.assertEqual(result["active_nodes"], result["pair"]["active_nodes"])
        self.assertLess(result["residual_W"], 1e-9)
