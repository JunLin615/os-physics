import unittest
import numpy as np

from os_physics.field_store import transfer_cells


class Projection(unittest.TestCase):
    def setUp(self):
        self.mesh = dict(frame="lab", nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                         tetrahedra=[[0,1,2,3]])
        self.split = dict(self.mesh, nodes_m=self.mesh["nodes_m"]+[[.5,0,0]],
                          tetrahedra=[[0,4,2,3],[4,1,2,3]])
        self.field = dict(mesh=self.mesh, unit="W/m3", name="heat", values=[0,12,0,0])

    def test_linear_and_reverse(self):
        r = transfer_cells(self.field, self.split, location="nodes")
        np.testing.assert_allclose(r["values"], [1.5,4.5])
        self.assertAlmostEqual(r["overlap_integral"], .5)
        back = transfer_cells(r, self.mesh, location="cells")
        np.testing.assert_allclose(back["values"], [3])
        self.assertFalse(back["incomplete_source"])

    def test_cross_cut(self):
        target = dict(self.split, nodes_m=self.mesh["nodes_m"]+[[0,.5,0]],
                      tetrahedra=[[0,1,4,3],[4,1,2,3]])
        field = dict(self.field, mesh=self.split, values=[[1,-1],[4,2]])
        r = transfer_cells(field, target, location="cells")
        # In xy the two small triangles cut at x=y=1/3. Lower target
        # receives 1/3 of its volume from the high-x source half.
        np.testing.assert_allclose(r["values"], [[2,0],[3,1]], atol=1e-14)
        np.testing.assert_allclose(r["unmapped_integral"], [0,0], atol=1e-14)

    def test_partial(self):
        half = dict(self.split, tetrahedra=self.split["tetrahedra"][:1])
        r = transfer_cells(self.field, half, location="nodes")
        self.assertEqual(r["incomplete_source"], [0])
        self.assertAlmostEqual(r["unmapped_integral"], .375)
        back = transfer_cells(r, self.mesh, location="cells")
        self.assertEqual(back["values"], [None])
        self.assertEqual(back["incomplete_target"], [0])
        self.assertAlmostEqual(back["overlap_by_cell"][0], .125)

    def test_invalid(self):
        for mesh in [dict(self.mesh, frame="part"),
                     dict(self.split, tetrahedra=self.split["tetrahedra"]+[[0,1,2,3]]),
                     dict(self.split, tetrahedra=[[0,1,2,4]])]:
            with self.assertRaises(ValueError):
                transfer_cells(self.field, mesh, location="nodes")
