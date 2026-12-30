import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_slab import _profile_error, _diffusivity_error


class ThermalUncertainty(unittest.TestCase):
    def test_piecewise_parabolas(self):
        # Independent integration at startup and after complete decay.
        nodes = np.array([.0, .2, 1.])
        err = dict(node_K=[.1,.4,.5], curvature_K_m2=[1.,3.])
        t = np.array([0., 1.e-16, 1000., 1001.])
        result = _profile_error(dict(z_m=nodes), err, 1., t)
        x,w = np.polynomial.legendre.leggauss(4)
        u = .5*(1+x)
        values = ((1-u)*.1+u*.4+.5*.2**2*u*(1-u),
                  (1-u)*.4+u*.5+1.5*.8**2*u*(1-u))
        self.assertAlmostEqual(result[0]**2, .5*w @ (.2*values[0]**2+.8*values[1]**2))
        self.assertAlmostEqual(result[-1], .5*w @ (.2*values[0]+.8*values[1]))

    def test_interior_diffusivities(self):
        values = np.array([.03,-.01,.001])
        times = np.array([-1.,-.9,0.,.5,1.])
        change = _diffusivity_error(.01,values,1e-5,[.6e-5,1.1e-5],times)
        for i in range(len(times)-1):
            t = np.linspace(times[i],times[i+1],50)-times[0]
            exponent = -np.outer(t,(np.pi*np.arange(1,4)/.01)**2)
            for d in np.linspace(.6e-5,1.1e-5,13):
                difference = values*(np.exp(d*exponent)-np.exp(1e-5*exponent))
                self.assertLessEqual(np.linalg.norm(difference,axis=1).max()/np.sqrt(2.), change[i]+1.e-16)

    def test_conserved_mean(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_profile.json").read_text())
        errors = dict(node_K=[.0001]*3,curvature_K_m2=[0.,0.])
        case.update(degree=3,pixels=8,panels=1,profile_error=errors,
                    diffusivity_range_m2_s=[.95e-5,1.05e-5])
        a = solve(case)
        b = solve(dict(case, profile_error=dict(errors, mean_K=0.)))
        np.testing.assert_allclose(a["thermal"]["profile_error_rms"], 2e-9)
        self.assertLess(b["thermal"]["profile_error_rms"][-1], 1.e-10)
        self.assertLess(b["impulse_N_s"][1], a["impulse_N_s"][1])
        for bad in (dict(profile_error={}),dict(diffusivity_range_m2_s=[1.1e-5,1.2e-5])):
            with self.assertRaises(ValueError):
                solve(dict(case,**bad))
