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

    def pattern(self):
        axis = [0.,.0005,.001]
        return dict(x_m=axis,y_m=axis,z_m=axis,increment_K=np.zeros((3,3,3)).tolist(),
                    curvature_K_m2=np.broadcast_to([-1e6,1e6],(2,2,2,3,2)).tolist())

    def test_shared_pattern(self):
        spec = dict(self.spec,residual_grid=self.pattern(),amplitude=[1.]*5)
        out = solve(dict(self.case,history=spec))["history"]
        self.assertEqual(out["amplitude"],[0.,0.])
        base = solve(dict(self.case,history=self.spec))["history"]
        np.testing.assert_allclose(out["bow_rad"],base["bow_rad"])
        spec["amplitude"] = spec["times_s"]
        out = solve(dict(self.case,history=spec))["history"]
        np.testing.assert_allclose(out["amplitude"],[.25,.25])
        radius = out["residual_grid"]["curvature"]["error_rad"]
        self.assertGreater(radius,0.)
        np.testing.assert_allclose(np.subtract(out["bow_rad"],base["bow_rad"]),
                                   [-radius/4,radius/4])

    def test_shared_support_and_negative_amplitude(self):
        springs = {key:[[.9*k,1.1*k] for k in self.case[key]]
                   for key in ("normal_N_m3","tangent_N_m3")}
        grid = self.pattern()
        grid["increment_K"][0][1][2] = 4.
        # For a uniform shutter the trapezoid sum of the piecewise linear
        # amplitude is independent of the shutter overlap implementation.
        t = np.array(self.spec["times_s"])
        amplitude = np.array([1.,-2.,-3.,-2.,1.])
        a = np.diff(t) @ (amplitude[:-1]+amplitude[1:])/2
        spec = dict(times_s=t.tolist(),delta_K=[[.5,-.5]]*5,shutter=[[0.,1.],[1.,1.]],
                    supports=dict(spatial=True,**springs),residual_grid=grid,
                    amplitude=amplitude.tolist())
        out = solve(dict(self.case,history=spec))["history"]
        np.testing.assert_allclose(out["amplitude"],[a,a])
        grid = {key:(np.multiply(value,a).tolist() if key=="increment_K" else value)
                for key,value in grid.items()}
        grid["curvature_K_m2"] = np.multiply(grid["curvature_K_m2"],abs(a)).tolist()
        point = solve(dict(self.case,delta_K=[.5,-.5],
                           uncertainty=dict(**spec["supports"],residual_grid=grid)))
        np.testing.assert_allclose(out["bow_rad"],point["uncertainty"]["bow_rad"],rtol=1e-12)

    def test_amplitude_error(self):
        spec = dict(times_s=[0.,1.],delta_K=[[0.,0.]]*2,shutter=[[0.,1.],[1.,1.]],
                    amplitude=[0.,1.],amplitude_acceleration_s2=[2.],residual_grid=self.pattern())
        out = solve(dict(self.case,history=spec))["history"]
        np.testing.assert_allclose(out["amplitude"],[1/3,2/3])
        for bad in (dict(amplitude=[1.]),dict(amplitude_acceleration_s2=[-1.]),
                    dict(supports={"spatial":1}),dict(supports={"delta_K":[1.,1.]})):
            with self.assertRaises(ValueError):
                solve(dict(self.case,history=dict(spec,**bad)))
        del spec["residual_grid"]
        with self.assertRaises(ValueError):
            solve(dict(self.case,history=spec))
