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

    def test_same_or_different_patterns(self):
        grid = self.pattern()
        t = self.spec["times_s"]
        u = [0.,.125,.375,.875,1.]
        p,q = dict(times_s=t,amplitude=t),dict(times_s=u,amplitude=[-v for v in u])
        def read(*groups):
            h = dict(self.spec,patterns=[dict(residual_grid=grid,traces=g) for g in groups])
            return solve(dict(self.case,history=h))["history"]
        shared = read([p,q])
        self.assertEqual(shared["patterns"][0]["amplitude"],[0.,0.])
        base = solve(dict(self.case,history=self.spec))["history"]["bow_rad"]
        np.testing.assert_allclose(shared["bow_rad"],base)
        independent = read([p],[q])
        for row,a in zip(independent["patterns"],[.25,-.25]):
            np.testing.assert_allclose(row["amplitude"],[a,a])
        r = independent["patterns"][0]["residual_grid"]["error_rad"]
        np.testing.assert_allclose(np.subtract(independent["bow_rad"],base),[-r/2,r/2])

    def test_original_time_intervals(self):
        # Mean of a linear segment is its midpoint. Mean interpolation
        # allowance on that same segment is A*h²/12, even when another
        # trace introduces extra knots inside it.
        p = dict(times_s=[0.,.25,1.],amplitude=[1.,3.,-2.],amplitude_acceleration_s2=[2.,4.])
        q = dict(times_s=[0.,.5,.75,1.],amplitude=[0.,1.,3.,1.],
                 amplitude_acceleration_s2=[3.,1.,0.])
        h = dict(times_s=[0.,1.],delta_K=[[0.,0.]]*2,shutter=[[0.,1.],[1.,1.]],
                 patterns=[dict(residual_grid=self.pattern(),traces=[p,q])])
        row = solve(dict(self.case,history=h))["history"]["patterns"][0]
        mean = .25*2+.75*.5+.5*.5+.25*2+.25*2
        r = (2*.25**3+4*.75**3+3*.5**3+.25**3)/12
        np.testing.assert_allclose(row["amplitude"],[mean-r,mean+r])

    def test_shared_delay_with_many_patterns(self):
        # Sixteen alternating triangular amplitudes. On the covered
        # interval, each pair sums to one across all delays.
        grid = self.pattern()
        grid["increment_K"][0][1][2] = 4.
        t = [0.,.5,1.]
        h = dict(times_s=t,delta_K=[[0.,0.]]*3,shutter=[[.4,1.],[.6,1.]],delay_s=[-.3,.3],
                 patterns=[dict(residual_grid=grid,traces=[dict(times_s=t,amplitude=a)])
                           for a in ([[0.,1.,0.],[1.,0.,1.]]*8)])
        out = solve(dict(self.case,history=h))["history"]
        g = out["patterns"][0]["residual_grid"]
        c,r = g["increment_rad"],g["error_rad"]
        np.testing.assert_allclose(out["bow_rad"],[8*(c-r),8*(c+r)])

    def test_invalid_patterns(self):
        p = dict(times_s=[0.,1.],amplitude=[1.,1.])
        for traces in ([],[dict(p,times_s=[.1,1.])],[dict(p,times_s=[1.,0.])],
                       [dict(p,unknown=1)],[dict(p,amplitude_acceleration_s2=[-1.])]):
            h = dict(self.spec,patterns=[dict(residual_grid=self.pattern(),traces=traces)])
            with self.assertRaises(ValueError):
                solve(dict(self.case,history=h))
        for bad in (dict(patterns=[]),dict(patterns=[{}]),dict(patterns=[{}],amplitude=[1.]*5)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,history=dict(self.spec,**bad)))

    def test_unused_early_peak(self):
        # A huge sample outside the covered span must not erase variation
        # between later saves when the shutter means are subtracted.
        t = [0.,.125,.25,.5,.75,1.]
        amp = [1e30,0.,.25,.5,.75,1.]
        grid = self.pattern()
        h = dict(self.spec,delay_s=[0.,0.],times_s=t,delta_K=[[0.,0.]]*6)
        single = dict(h,residual_grid=grid,amplitude=amp)
        p = dict(residual_grid=grid,traces=[dict(times_s=t,amplitude=amp)])
        multi = dict(h,patterns=[p])
        for row in (solve(dict(self.case,history=single))["history"],
                    solve(dict(self.case,history=multi))["history"]["patterns"][0]):
            np.testing.assert_allclose(row["amplitude"],[.25,.25])

    def test_switched_node_weights(self):
        grid = self.pattern()
        del grid["curvature_K_m2"]
        grid["increment_K"][0][1][2] = 1.
        grid["node_error_K"] = np.full((3,3,3),.1).tolist()
        grid["common_error_K"] = .02
        swap = dict(tangent_N_m3=self.case["tangent_N_m3"][::-1])
        schedule = dict(states=[{},swap],switch_s=[.5],sequence=[0,1])
        h = dict(self.spec,times_s=[0.,1.],delta_K=[[0.,0.]]*2,
                 support_schedule=schedule,residual_grid=grid,amplitude=[1.,1.])
        out = solve(dict(self.case,history=h))["history"]
        # At delay d the signed weights are ±(1-4|d|). Each static
        # calculation uses the original single-grid transfer path.
        static = []
        for state in schedule["states"]:
            case = dict(self.case,delta_K=[0.,0.],uncertainty=dict(residual_grid=grid),**state)
            static.append(solve(case)["uncertainty"]["residual_grid"])
        a,b = static
        w = np.subtract(b["sensitivity_rad_K"],a["sensitivity_rad_K"])
        center = b["increment_rad"]-a["increment_rad"]
        radius = .1*abs(w).sum()+.02*abs(w.sum())+a["remainder_rad"]+b["remainder_rad"]
        separate = a["error_rad"]+b["error_rad"]
        self.assertLess(radius,separate)
        for key,r in (("bow_rad",radius),("separate_node_bow_rad",separate)):
            ends = np.outer([.2,1.],[center-r,center+r])
            np.testing.assert_allclose(out[key],[ends.min(),ends.max()],rtol=1e-12)
        np.testing.assert_allclose([s["amplitude"] for s in out["states"]],[[-1.,-.2],[.2,1.]])

        # A retained spring state must see exact constant-pattern cancellation.
        h["support_schedule"] = dict(states=[{}],switch_s=[.5],sequence=[0,0])
        self.assertEqual(solve(dict(self.case,history=h))["history"]["bow_rad"],[0.,0.])

    def test_switch_inside_acceleration_span(self):
        # Full rectangular exposure with B on [1/4,1/2]. The lower and
        # upper envelopes are t² and 2t-t² over the ORIGINAL second.
        schedule = dict(states=[{},dict(tangent_N_m3=[0.,0.])],
                        switch_s=[.25,.5],sequence=[0,1,0])
        p = dict(times_s=[0.,1.],amplitude=[0.,1.],amplitude_acceleration_s2=[2.])
        h = dict(times_s=[0.,1.],delta_K=[[0.,0.],[1.,0.]],shutter=[[0.,1.],[1.,1.]],
                 acceleration_K_s2=[[2.,0.]],support_schedule=schedule,
                 patterns=[dict(residual_grid=self.pattern(),traces=[p])])
        a,b = solve(dict(self.case,history=h))["history"]["states"]
        lo = (.5**3-.25**3)/3
        hi = .5**2-.25**2-lo
        for state,expected in ((a,[1/3-lo,2/3-hi]),(b,[lo,hi])):
            np.testing.assert_allclose(state["delta_K"][0],expected)
            np.testing.assert_allclose(state["patterns"][0]["amplitude"],expected)

    def test_shared_clock_across_supports(self):
        # An extra state with identical stiffness does not change a
        # single-window constant response. Separate delay hulls would.
        schedule = dict(states=[{},{}],switch_s=[.5],sequence=[0,1])
        h = dict(times_s=[0.,1.],delta_K=[[1.,-1.]]*2,delay_s=[-.3,.3],
                 shutter=[[.4,1.],[.6,1.]],support_schedule=schedule)
        out = solve(dict(self.case,history=h))["history"]
        fixed = solve(dict(self.case,delta_K=[1.,-1.]))
        np.testing.assert_allclose(out["bow_rad"],fixed["bow_rad"],atol=1e-15)
        for state in out["states"]:
            np.testing.assert_allclose(state["delta_K"][0],[0.,1.],atol=1e-14)

    def test_invalid_schedule(self):
        s = dict(states=[{},{}],switch_s=[.5],sequence=[0,1])
        for change in (dict(states=[{},{"normal_N_m3":[0.,1.]}]),dict(sequence=[0,True]),
                       dict(sequence=[1,1]),dict(switch_s=[1.]),dict(states=[{},{"bogus":1}]),
                       dict(switch_s=[.5,.5],sequence=[0,1,0])):
            with self.assertRaises(ValueError):
                solve(dict(self.case,history=dict(self.spec,support_schedule=dict(s,**change))))
        with self.assertRaises(ValueError):
            solve(dict(self.case,history=dict(self.spec,support_schedule=s,supports={})))

    def test_switched_spatial_uncertainty(self):
        # With disjoint windows, the two static ranges enter with
        # opposite signs, including the uncertain spring budget.
        supports = dict(spatial=True,normal_N_m3=[[1.9e12,2.1e12],[4.9e12,5.1e12]])
        swap = dict(tangent_N_m3=self.case["tangent_N_m3"][::-1])
        schedule = dict(states=[dict(supports=supports),swap],switch_s=[.5],sequence=[0,1])
        h = dict(self.spec,delta_K=[[1.,-1.]]*5,delay_s=[0.,0.],support_schedule=schedule)
        case = dict(self.case,delta_K=[1.,-1.])
        a = solve(dict(case,uncertainty=supports))["uncertainty"]["bow_rad"]
        b = solve(dict(case,**swap))["bow_rad"]
        out = solve(dict(case,history=h))["history"]
        np.testing.assert_allclose(out["bow_rad"],np.subtract(b,a[::-1]),atol=1e-15)
