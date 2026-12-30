import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_section import spectrum, thermal


class Section(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_section.json").read_text())
        self.case.update(degree=3,pixels=8,panels=1)

    def test_nonuniform_bilinear_quadrature(self):
        y,z = [0,.41,1.],[0,.13,.93,1.]
        data = np.array([[3.,1.,2.,2.],[2.,-1.,4.,1.],[.2,.3,.8,.4]])
        result = spectrum(1.,y,z,data,[5,7])
        # Integrate the interpolant against all modes independently.
        x,w = np.polynomial.legendre.leggauss(24)
        def points(axis,n):
            points = np.concatenate([a+(b-a)*(1+x)/2 for a,b in zip(axis,axis[1:])])
            weights = np.outer(np.diff(axis),w/2).ravel()
            interp = np.array([np.interp(points,axis,row) for row in np.eye(len(axis))])
            modes = np.cos(np.outer(np.arange(n+1)*np.pi,points))*weights
            modes[1:] *= 2
            return interp,modes,weights
        a,my,wy = points(y,5)
        b,mz,wz = points(z,7)
        field = a.T @ data @ b
        coeff = my @ field @ mz.T
        np.testing.assert_allclose(result["cosine_K"],coeff,atol=1.e-14)
        norm = np.outer([1]+[.5]*5,[1]+[.5]*7)
        energy = np.sum(norm*coeff**2)+np.sum(np.square(result["initial_tail_rms_K"]))
        self.assertAlmostEqual(energy, wy @ field**2 @ wz)

    def test_mixed_mode(self):
        # Product (1-2y)(1-2z). Pure gradients vanish.
        spec = dict(y_m=[0,1],z_m=[0,1],delta_K=[[1,-1],[-1,1]],modes=[1,1])
        result = thermal(1.,[0.,.2],[.2,.3],1.,spec)
        np.testing.assert_allclose(result["axial_strain_gradient_per_m"],0.,atol=1.e-40)
        rms = .5*(8/np.pi**2)**2*np.sqrt(-np.expm1(-.2*np.pi**2)/(.2*np.pi**2))
        self.assertAlmostEqual(result["mixed_rms"][0],rms)
        self.assertGreater(result["axial_strain_error_rms"][0],rms)

    def test_reduction(self):
        data = self.case
        section = data["initial_section"]
        section["delta_K"] = [[.01,.001,.001]]*2
        result = solve(data)
        profile = dict(z_m=section["z_m"],delta_K=section["delta_K"][0],modes=12)
        slab = dict(data,kind="guide_slab",joint=True,diffusivity_m2_s=1.e-5,initial_profile=profile)
        del slab["initial_section"]
        old = solve(slab)
        self.assertEqual(result["thermal"]["initial_tail_rms_K"][::2],[0.,0.])
        self.assertAlmostEqual(result["thermal"]["mean_motion_m"]*1e9,1.212)
        np.testing.assert_allclose(np.asarray(result["thermal"]["axial_strain_gradient_per_m"])[:,1],
                                   old["thermal"]["axial_gradient_z_per_m"])
        self.assertLess(result["thermal"]["tail_rms"][0], old["thermal"]["tail_rms"][0])

    def test_additive_and_invalid(self):
        out = spectrum(1,[0,1],[0,1],[[1,0],[0,-1]],[3,3])
        self.assertEqual(out["initial_tail_rms_K"][2],0.)
        for fields in (dict(y_m=[1,2]),dict(modes=[0,1]),dict(delta_K=[[0]])):
            with self.assertRaises(ValueError):
                solve(dict(self.case,initial_section=dict(self.case["initial_section"],**fields)))
