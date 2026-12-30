import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_section import _initial_error, _ramp_box


class SectionError(unittest.TestCase):
    def test_quadratic_curvature(self):
        # Unit square error y(1-y)+2z(1-z), zero at all nodes.
        section = dict(y_m=[0,1],z_m=[0,1])
        data = dict(node_K=[[0,0],[0,0]],yy_K_m2=[[2]],zz_K_m2=[[4]])
        mean,square = _initial_error(section,data)
        self.assertAlmostEqual(mean,.5)
        self.assertAlmostEqual(square,5/30+4/36)
        clipped,same = _initial_error(section,dict(data,mean_K=.1))
        self.assertEqual(clipped,.1)
        self.assertEqual(square,same)

    def test_diffusivity_chords(self):
        # Direct integration in space and time at interior and endpoint D.
        t = np.array([-.1,0.,.2,.75])
        u = np.array([1.,.15,-.2])
        slope = np.array([-2.1,-1.8,-1.5,-.1])
        result = _ramp_box(1.,t,[.05,.17],u,slope,4)
        x,w = np.polynomial.legendre.leggauss(40)
        x,w = (x+1)/2,w/2
        k = np.pi*np.arange(1,4)
        basis = np.cos(np.outer(k,x))
        for i,h in enumerate(np.diff(t)):
            trial = np.outer(slope[i]+x*(slope[i+1]-slope[i]),x-.5)
            for d in np.linspace(.05,.17,17):
                exact = (u*np.exp(-np.outer(t[i]-t[0]+x*h,d*k**2))) @ basis
                self.assertLess(np.sqrt(w @ (exact-trial)**2 @ w),result[i])

    def test_constant_shift_and_invalid(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_section.json").read_text())
        data.update(degree=3,pixels=4,panels=1)
        box = [[1.8e-5,2.2e-5],[.95e-5,1.05e-5]]
        errors = dict(node_K=[[1.e-4]*3]*2,yy_K_m2=[[0,0]],zz_K_m2=[[0,0]])
        result = solve(dict(data,section_error=errors,diffusivity_range_m2_s=box))
        np.testing.assert_allclose(result["thermal"]["section_error_rms"],2.e-9)
        self.assertEqual(result["thermal"]["axial_strain_gradient_per_m"],
                         solve(data)["thermal"]["axial_strain_gradient_per_m"])
        for fields in (dict(diffusivity_range_m2_s=box[::-1]),dict(diffusivity_panels=0),
                       dict(section_error=dict(errors,mean_K=-1)),
                       dict(section_error=dict(errors,yy_K_m2=[[0,-1]]))):
            with self.assertRaises(ValueError):
                solve(dict(data,**fields))
