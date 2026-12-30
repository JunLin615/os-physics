import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_stress import _shears


class StripStress(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        self.case.update(continuum=True, degree=3, pixels=12, panels=12)

    def test_traction_and_divergence(self):
        # Independently differentiate all columns at interpolation nodes.
        p = 4
        x = np.linspace(-1.,1.,p+2)
        v = np.vander(x, increasing=True)
        deriv = v @ np.diag(np.arange(1,len(x)),1) @ np.linalg.inv(v)
        for block in _shears(x,p,2.,1.,free_end=True):
            s = block.reshape(6,len(x),len(x),len(x),-1)
            np.testing.assert_allclose(s[[0,3,4],-1],0.,atol=1e-12)
            np.testing.assert_allclose(s[[3,4],0],0.,atol=1e-12)
            np.testing.assert_allclose(s[[1,3,5]][:,:,[0,-1]],0.,atol=1e-12)
            np.testing.assert_allclose(s[[2,4,5],:,:,-1],0.,atol=1e-12)
            np.testing.assert_allclose(s[[4,5],:,:,0],0.,atol=1e-12)
            for row in ((0,3,4),(3,1,5),(4,5,2)):
                divergence = sum(f*np.moveaxis(np.tensordot(deriv,s[k],axes=(1,i)),0,i)
                                 for i,(k,f) in enumerate(zip(row,(1,2,2))))
                np.testing.assert_allclose(divergence,0.,atol=1e-11)

    def test_uniform_solution(self):
        for iterations in (1,40):
            out = solve(dict(self.case, guide_z_m=[0.,.01], load_N=0., skew_m=0.,
                             iterations=iterations))["continuum"]
            pressure = 1.5e-9/(1/5e12+.36*.02/70e9+.64/5e14)
            exact = 4/3*.25*pressure*1e-4
            lo,hi = out["impulse_N_s"]
            self.assertLess(lo, exact)
            self.assertGreater(hi, exact)
            for a,b in out["offset_m"]:
                self.assertTrue(a <= 0 <= b)

    def test_uncertain_lower_support(self):
        out = solve(dict(self.case,guide_edge_error_m=[0.,.00025]))
        self.assertEqual(out["continuum"]["covered_columns"],5)
        self.assertGreater(out["continuum"]["max_guide_J"],0.)
        lo,hi = out["continuum"]["impulse_N_s"]
        self.assertLess(lo,out["impulse_N_s"][0])
        self.assertGreater(hi,out["impulse_N_s"][1])

    def test_invalid(self):
        for fields in (dict(continuum=1),dict(degree=2)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,**fields))
