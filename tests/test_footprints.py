import unittest
import numpy as np
from os_physics import solve


class Footprints(unittest.TestCase):
    def setUp(self):
        self.case = dict(kind="transfer", operation="footprints", frame="bench", mesh_frame="bench",
                         source="uniform cell", points_m=[[.5,.5,0]], cell_edges_m=[[1,0,0],[0,1,0]],
                         nodes_m=[[0,0,0],[1,0,0],[1,1,0],[0,1,0]], triangles=[[2,1,0],[3,2,0]],
                         power_W=[6], total_W=6)

    def test_uniform(self):
        out = solve(self.case)
        np.testing.assert_allclose(out["nodal_power_W"], [2,1,2,1])
        np.testing.assert_allclose(out["covered_centroid_shift_m"], 0, atol=1e-14)
        self.assertAlmostEqual(out["balance_error_W"], 0.)

    def test_partial_even_with_center_inside(self):
        self.case["points_m"] = [[.75,.5,0]]
        out = solve(self.case)
        self.assertAlmostEqual(out["mapped_W"], 4.5)
        self.assertAlmostEqual(out["unmapped_W"], 1.5)
        self.assertEqual(out["uncovered_indices"], [0])
        self.assertIsNone(out["covered_centroid_shift_m"])

    def test_discontinuous(self):
        self.case.update(points_m=[[.25,.5,0],[.75,.5,0]], power_W=[1,5],
                         cell_edges_m=[[.5,0,0],[0,1,0]])
        out = solve(self.case)
        self.assertAlmostEqual(out["mapped_W"], 6.)
        self.assertAlmostEqual(np.dot(out["nodal_power_W"], [0,1,1,0]), 4.)
        self.case["points_m"][0][0] = .3
        with self.assertRaisesRegex(ValueError, "overlap"):
            solve(self.case)
