import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_exposure import _controls, _integrals, _expose


class Exposure(unittest.TestCase):
    def test_polynomial(self):
        # On [0,1], g=2t, fraction=t².
        out = _integrals(np.array([0.,1.]),np.array([1.]),np.array([[0.,0.],[1.,2.]]),0.)
        np.testing.assert_allclose(out[:,0],[1.,.5,4/3])

    def test_delay(self):
        t = np.array([0.,.25,.75,1.])
        beta = np.array([1.,-.5,.25])
        shutter = np.array([[.25,.7],[.3,.2],[.5,1.5],[.75,.5]])
        controls = np.vstack(list(_controls(t,beta,shutter,(-.2,.23),3)))
        # Independent 4-point piecewise integration, including jumps.
        x,w = np.polynomial.legendre.leggauss(4)
        for delay in np.linspace(-.2,.23,41):
            cuts = np.unique(np.r_[t,shutter[:,0]+delay])
            a,b = cuts[:-1],cuts[1:]
            q = a[:,None]+(b-a)[:,None]*(1+x)/2
            g = np.interp(q-delay,*shutter.T,left=0.,right=0.)
            ids = np.searchsorted(t,a,side="right")-1
            r = (q-t[ids,None])/np.diff(t)[ids,None]
            path = r+beta[ids,None]*r*(r-1)
            for i,values in enumerate((g,g*path,g*g)):
                sums = np.bincount(ids,(b-a)*(values @ w)/2)
                self.assertTrue(np.all(sums >= controls[:,i].min(axis=0)-1.e-14))
                self.assertTrue(np.all(sums <= controls[:,i].max(axis=0)+1.e-14))

    def test_common_shutter_and_calibration(self):
        t = np.array([0.,1.,2.])
        moments = np.array([[[3.,.25,-.5],[3.,.25,-.5],[3.,.25,-.5]]])
        spec = dict(shutter=[[0.,0.],[1.,2.]],force_error_N=.1,moment_error_N_m=[.02,.05])
        out = _expose(spec,t,1,np.zeros(2),1.,moments,np.zeros(2),np.array([.1,100.]))
        r = .1*np.sqrt(4/3)
        np.testing.assert_allclose(out["impulse_N_s"],[2.9-r,3.1+r])
        np.testing.assert_allclose(out["offset_m"][1],
                                   [(-.55-r/np.sqrt(12))/(2.9-r),(-.45+r/np.sqrt(12))/(3.1+r)])

    def test_full(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_section.json").read_text())
        data.update(degree=3,pixels=6,panels=1,stiffness_range_N_m3=[4.e12,6.e12],
                    exposures={"full":dict(shutter=[[0.,1.],[4.,1.]])})
        out = solve(data)
        for key in ("impulse_N_s","centered_moment_N_m_s","offset_m"):
            if out[key] is None:
                self.assertIsNone(out["exposures"]["full"][key])
            else:
                np.testing.assert_allclose(out[key],out["exposures"]["full"][key],rtol=1.e-12)

    def test_invalid(self):
        spec = dict(shutter=[[0,1],[1,1]])
        for fields in (dict(delay_s=[-.1,.1]),dict(shutter=[[0,1],[1,-1]]),
                       dict(force_error_N=-1.),dict(subdivisions=True)):
            with self.assertRaises(ValueError):
                _expose(dict(spec,**fields),np.array([0.,1.]),1,np.zeros(1),1.,
                        np.ones((1,2,3)),np.zeros(1),np.zeros(1))
