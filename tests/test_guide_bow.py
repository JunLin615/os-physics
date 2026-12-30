import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.guide_bow import area_bow,compare
from benchmarks.bath_bow import model
from os_physics import solve
from os_physics.guide_bow import _static,_fields


class Bow(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case["degree"] = 4

    def test_static_modes(self):
        # Differentiate each stress column in physical coordinates.
        p,h = 5,.63
        x = np.linspace(-1.,1.,p+2)
        v = np.vander(x,increasing=True)
        deriv = v @ np.diag(np.arange(1,len(x)),1) @ np.linalg.inv(v)
        for block in _static(x,p,h,np.array([0.,.1])):
            s = block.reshape(6,len(x),len(x),len(x),-1)
            np.testing.assert_allclose(s[[0,3,4]][:,[0,-1]],0.,atol=1.e-12)
            np.testing.assert_allclose(s[[1,3,5]][:,:,[0,-1]],0.,atol=1.e-12)
            np.testing.assert_allclose(s[[4,5]][:,:,:,0],0.,atol=1.e-12)
            for row in ((0,3,4),(3,1,5),(4,5,2)):
                divergence = sum(f*np.moveaxis(np.tensordot(deriv,s[k],axes=(1,i)),0,i)
                                 for i,(k,f) in enumerate(zip(row,(2.,2.,2/h))))
                np.testing.assert_allclose(divergence,0.,atol=2.e-11)

    def test_reciprocity(self):
        rhs,u,r = _fields(4,.7,.28,np.array([.3,.4]),np.array([0.,3.]),np.array([.1,.3]))
        np.testing.assert_allclose(u.T @ u,u.T @ rhs,atol=1.e-11)
        np.testing.assert_allclose(u.T @ r,0.,atol=1.e-11)

    def test_constant_curvature(self):
        # Manufactured quadratic displacement on a triangulated square.
        case = model(2,2,2,0.)
        xyz = np.asarray(case["nodes_m"])
        faces = case["foundations"][1]["faces"]
        edges = [tuple(sorted((f[i],f[i-1]))) for f in faces for i in range(3)]
        def values(x):
            return [[0.,0.,v[0]**2+v[1]-.7] for v in x]
        data = dict(displacement_m=values(xyz),mid_edges=edges,
                    mid_displacement_m=values(xyz[edges].mean(axis=1)))
        self.assertAlmostEqual(area_bow(case,data),-.001,places=11)

    def test_supported(self):
        out = solve(self.case)
        low,high = out["bow_rad"]
        self.assertLess(high,0.)
        tet = compare(4,4,2,2.e15,True)
        self.assertLess(low,tet["bow_rad"])
        self.assertLess(tet["bow_rad"],high)
        self.assertAlmostEqual(out["radius_rad"],
                               .5*np.sqrt(out["thermal_gap_J"]*out["observation_gap_per_J"]))
        opposite = solve(dict(self.case,alpha_per_K=-self.case["alpha_per_K"]))
        np.testing.assert_allclose(opposite["bow_rad"],[-high,-low],rtol=1.e-10)

    def test_invalid(self):
        for fields in (dict(normal_N_m3=[0.,1.]),dict(tangent_N_m3=[-1.,0.]),
                       dict(degree=2),dict(nu=.5)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,**fields))
