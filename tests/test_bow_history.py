import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._bow_history import _controls


class BowHistory(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(degree=4,patches_m=[.0004,.0002,.0002])
        t = [0.,.1,.35,.65,1.]
        self.spec = dict(times_s=t,delta_K=[[x,-x] for x in t],delay_s=[-.2,.2],
                         shutter=[[.5,1.],[.75,1.]],reference=[[.25,2.],[.5,2.]])

    def test_common_clock(self):
        data = solve(dict(self.case,history=self.spec))
        out = data["history"]
        self.assertTrue(out["difference"])
        np.testing.assert_allclose(out["delta_K"],[[.25,.25],[-.25,-.25]],atol=1e-14)
        fixed = solve(dict(self.case,delta_K=[.25,-.25]))
        np.testing.assert_allclose(out["bow_rad"],fixed["bow_rad"],atol=1e-14)
        np.testing.assert_allclose(data["bow_rad"],solve(self.case)["bow_rad"],atol=1e-14)

    def test_exact_cancellation(self):
        spec = dict(self.spec,reference=[[.5,2.],[.75,2.]],acceleration_K_s2=[[1.,2.]]*4)
        data = solve(dict(self.case,history=spec))
        self.assertEqual(data["history"]["bow_rad"],[0.,0.])

    def test_quadratic(self):
        # On [0,1], t² lies on the lower boundary and 2t-t² on the upper.
        spec = dict(times_s=[0.,1.],delta_K=[[0.,4.],[1.,4.]],
                    shutter=[[0.,1.],[1.,1.]],acceleration_K_s2=[[2.,0.]])
        data = solve(dict(self.case,history=spec))["history"]
        self.assertFalse(data["difference"])
        np.testing.assert_allclose(data["delta_K"],[[1/3,2/3],[4.,4.]])

    def test_crossing_shutters(self):
        t = np.asarray(self.spec["times_s"])
        y = np.array([[0,2],[3,-2],[1,-3],[0,2],[-3,1]])
        acc = np.array([[1.,3.],[4.,8.],[0.,8.],[.5,0.]])
        a = np.array([[.2,0.],[.4,2.],[.7,0.]])
        b = np.array([[.3,1.],[.8,1.]])
        spec = dict(self.spec,delta_K=y,shutter=a,reference=b,acceleration_K_s2=acc)
        # Unit-mass triangle minus rectangle switches sign at .55 s.
        x,w = np.polynomial.legendre.leggauss(6)
        controls = np.vstack(list(_controls(spec)))
        for d in np.linspace(-.2,.2,21):
            cuts = np.unique(np.r_[t,np.array([.2,.3,.4,.55,.7,.8])+d])
            pieces = np.zeros((2,2))
            for l,r in zip(cuts,cuts[1:]):
                if r-l<1e-14:
                    continue
                q = (l+r)/2+x*(r-l)/2
                g = 2*(np.interp(q-d,*a.T,left=0,right=0)-np.interp(q-d,*b.T,left=0,right=0))
                values = np.column_stack([np.interp(q,t,v) for v in y.T])
                i = np.searchsorted(t,(l+r)/2)-1
                pieces[0] += (r-l)/2*(w*g) @ values
                pieces[1] += (r-l)/4*(w @ (abs(g)*(q-t[i])*(t[i+1]-q)))*acc[i]
            fixed = next(_controls(dict(spec,delay_s=[d,d])))[0]
            np.testing.assert_allclose(fixed,pieces,atol=1e-14)
            self.assertTrue(np.all(pieces>=controls.min(axis=0)-1e-14))
            self.assertTrue(np.all(pieces<=controls.max(axis=0)+1e-14))

    def test_invalid(self):
        for bad in (dict(times_s=[0.,1.,.1,.2,1.]),dict(delay_s=[0.,.26]),
                    dict(reference=[[.1,0.],[.2,0.]]),dict(acceleration_K_s2=[[-1.,1.]]*4),
                    dict(subdivisions=True),dict(shutter=[])):
            with self.assertRaises(ValueError):
                list(_controls(dict(self.spec,**bad)))
