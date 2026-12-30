import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_transfer import _lift


class ShearTransfer(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_strip.json").read_text())
        self.case.update(continuum=True,shear_transfer=True,degree=3,pixels=8,panels=8)

    def test_lift(self):
        # Polynomial differentiation on each cell independently.
        p,L,W = 4,1.3,.81
        t = np.array([2.,-1.,-4.,3.])
        x = np.linspace(-1.,1.,p+2)
        v = np.vander(x,increasing=True)
        deriv = v @ np.diag(np.arange(1,len(x)),1) @ np.linalg.inv(v)
        s = _lift(p,x,x,x,t,L,W)
        np.testing.assert_allclose(s[[3,4],0],0.,atol=1e-13)
        np.testing.assert_allclose(s[[0,4],-1],0.,atol=1e-13)
        np.testing.assert_allclose(s[3,-1],(1-x[:,None,None]**2)*t[:,None]*np.ones_like(x))
        np.testing.assert_allclose(s[[1,3,5]][:,:,[0,-1]],0.,atol=1e-13)
        np.testing.assert_allclose(s[[2,4,5]][:,:,:,-1,-1],0.,atol=1e-13)
        np.testing.assert_allclose(s[[4,5]][:,:,:,0,0],0.,atol=1e-13)
        np.testing.assert_allclose(s[[2,4,5]][:,:,:,:-1,-1],s[[2,4,5]][:,:,:,1:,0],atol=1e-13)
        for row in ((0,3,4),(3,1,5),(4,5,2)):
            div = sum(f*np.moveaxis(np.tensordot(deriv,s[k],axes=(1,i)),0,i)
                      for k,i,f in zip(row,(0,1,3),(2/L,2/W,2*len(t)/W)))
            np.testing.assert_allclose(div,0.,atol=2e-12)

    def test_full_support(self):
        out = solve(dict(self.case,guide_z_m=[0.,.01],nu=.26))["continuum"]
        lifted = out["shear_transfer"]
        self.assertEqual(max(lifted["fractions"]),0.)
        for key in ("max_bulk_J","max_guide_J","impulse_N_s","centered_moment_N_m_s"):
            np.testing.assert_allclose(out[key],lifted[key],rtol=1e-10)

    def test_partial(self):
        spec = dict(range_N_m3=[4.9e14,5.1e14],spatial=True,motion_rms_m=1e-12)
        for sign in (-1,1):
            out = solve(dict(self.case,guide_edge_error_m=[0.,.00025],backing_error=spec,
                             normal=[3,sign*4,0]))["continuum"]
            lifted = out["shear_transfer"]
            self.assertGreater(max(lifted["fractions"]),0.)
            self.assertGreater(lifted["impulse_N_s"][0],out["impulse_N_s"][0])
            self.assertLess(lifted["impulse_N_s"][0],out["impulse_N_s"][1])

    def test_invalid(self):
        for extra in (dict(continuum=False),dict(shear_transfer=1),dict(pixels=1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,**extra))
