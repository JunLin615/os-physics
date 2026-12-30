import json
from pathlib import Path
import unittest

import mpmath as mp
import numpy as np
from scipy.integrate import quad

from os_physics import solve
from os_physics.fin_pair import _memory


class Lag(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/fin_pair.json").read_text())
        self.case.update(width_pairs=12,tip_pairs=2,near_error_K=0.)

    def test_shifted_kernel(self):
        d,alpha = .004,4e-6
        for beta in [0.1,0.3,0.300001,1.,50.,1000.]:
            gamma = .3
            age = np.array([0.,.1,.5,1.])
            found = _memory(age,d,alpha,gamma,beta)
            self.assertEqual(found[0],0)
            for t,v in zip(age[1:],found[1:]):
                def f(x):
                    return (np.exp(-d*d/(4*alpha*x)-gamma*x-beta*(t-x))
                            *d/np.sqrt(4*np.pi*alpha*x**3))
                self.assertAlmostEqual(quad(f,0,t,epsabs=1e-13)[0],v,places=12)

    def test_invert(self):
        for a,b in [(0,.2),(.1,.3),(.4,.2),(.1,25.)]:
            data = dict(self.case,times_s=[0.,4.],near_K=[300.,304.],
                        near_lag_s=a,far_lag_s=b,far_width_m=.001)
            row = solve(data)
            with mp.workdps(27):
                def transform(s):
                    q = mp.sqrt((s+.04)/4e-6)
                    spatial = mp.cosh(q*.013)/mp.cosh(q*.02)/mp.cosh(q*.0005)
                    return spatial*(1+a*s)/(1+b*s)/s**2
                ref = float(mp.invertlaplace(transform,4,method="talbot"))
            self.assertLess(abs(row["rise_K"][-1]-ref),row["radius_K"][-1]+2e-12)
            self.assertLess(row["radius_K"][-1],.001)
            self.assertAlmostEqual(row["input_gain_bound"],
                                   (a/b+abs(1-a/b))*row["steady_gain"])

    def test_cancellation_and_adjoint(self):
        nominal = solve(self.case)
        same = solve(dict(self.case,near_lag_s=1.5,far_lag_s=1.5))
        self.assertEqual(nominal["far_K"],same["far_K"])
        case = dict(self.case,near_lag_s=.8,far_lag_s=.5,
                    knot_weights=[[0,1,0,0,-1,0,0]],far_width_m=.002)
        a,b = solve(case),solve(dict(case,clock_Hz=100))
        np.testing.assert_allclose(a["far_K"],b["far_K"],rtol=0,atol=1e-10)
        np.testing.assert_allclose(a["knot_sensitivities"],b["knot_sensitivities"],rtol=0,atol=1e-11)

    def test_invalid(self):
        for change in [dict(near_lag_s=1),dict(far_lag_s=-1),dict(near_lag_s=True),
                       dict(far_lag_s=1,compare_point=True),
                       dict(far_lag_s=1,near_lag_s=1,near_K=[301]*7)]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,**change))
        data = json.loads((Path(__file__).resolve().parents[1]/"examples/fin_lag.json").read_text())
        with self.assertRaises(ValueError):
            solve(dict(data,subtract_initial=False))
