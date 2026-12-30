import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._bow_grid import transfer


class Grid(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(degree=3)
        self.grid = dict(x_m=[0.,.0004,.001],y_m=[0.,.001],z_m=[0.,.001],
                         increment_K=[[[-.1,.1]]*2]*3)

    def test_integrals(self):
        # x z in normalized coordinates, integrated against x² z.
        x,w = np.polynomial.legendre.leggauss(5)
        x,w = (x+1)/2,np.sqrt(w/2)
        sensor = np.einsum('i,j,k->ijk',w*x*x,w,w*x)
        data = dict(self.grid,increment_K=[[[0.,v]]*2 for v in (0.,.4,1.)],
                    node_error_K=[[[.01,.01]]*2]*3)
        out = transfer(data,[.001]*3,sensor,0.,0.,-2.)
        self.assertAlmostEqual(out["increment_rad"],-1/6)
        self.assertAlmostEqual(out["node_error_rad"],.01/3)
        self.assertAlmostEqual(out["rms_K"],1/3)

    def test_shared_offset(self):
        x,w = np.polynomial.legendre.leggauss(5)
        w = np.sqrt(w/2)
        sensor = np.einsum("i,j,k->ijk",x*w,w,w)
        data = dict(self.grid,common_error_K=.2,node_error_K=[[[.2,.2]]*2]*3)
        out = transfer(data,[.001]*3,sensor,0.,0.,1.)
        self.assertAlmostEqual(out["common_error_rad"],0.)
        self.assertGreater(out["node_error_rad"],.04)

    def test_affine(self):
        # A trilinear field that also has an independent affine solution.
        out = solve(dict(self.case,uncertainty=dict(residual_grid=self.grid)))["uncertainty"]
        data = out["residual_grid"]
        self.assertAlmostEqual(data["rms_K"],.1/np.sqrt(3))
        delta = np.array(self.case["delta_K"])+[-.1,.1]
        direct = solve(dict(self.case,delta_K=delta.tolist()))
        self.assertLess(out["bow_rad"][0],direct["center_rad"])
        self.assertGreater(out["bow_rad"][1],direct["center_rad"])
        self.assertAlmostEqual(data["increment_rad"],direct["center_rad"]
                               -solve(self.case)["center_rad"],places=12)

    def test_invalid(self):
        for change in (dict(x_m=[0,.001,.001]),dict(y_m=[0,.01]),dict(node_error_K=[-1.])):
            with self.assertRaises(ValueError):
                transfer(dict(self.grid,**change),[.001]*3,np.ones((4,4,4)),0.,0.,1.)
