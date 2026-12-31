"""Check a single link against beam solutions and independent mass integrals."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve
from test_stage_beam_drive import instrument


def distributed():
    case = instrument()
    case["stages"][1]["beam"].update(line_mass_kg_m=2., rotary_kg_m=.12, shear_N=300.)
    return case


class Distributed(unittest.TestCase):
    def test_body_load(self):
        case = distributed()
        del case["motion"]
        case["gravity_m_s2"][0] = 1.
        row = solve(case)["positions"][0]["static"]
        root, tip = row["pose_m_rad"]
        # L = 2, end load 3 N, uniform 2 N/m and root carriage 2 N.
        self.assertAlmostEqual(root[0], 9/400)
        self.assertAlmostEqual(root[4], 10/600)
        self.assertAlmostEqual(tip[0]-root[0]-2*root[4],
                               (3*8/3+2*16/8)/100+(3*2+2*4/2)/300)
        self.assertAlmostEqual(tip[4]-root[4], (3*4/2+2*8/6)/100)

    def test_drive(self):
        # Independent closed-form interpolation in x, pitch, yaw at both ends.
        # With shear factor 1/2, tip translation shape (t+3t²−2t³)/2.
        from numpy.polynomial import Polynomial as P
        t = P([0.,1.])
        a = (t+3*t*t-2*t**3)/2
        b = 1.5*t*(1-t)
        zero = P([0.])
        displacement = [1-a, 2*t-t*t-a, zero, a, t*t-a, zero]
        pitch = [-b, 1-t-b, zero, b, t-b, zero]
        yaw = [zero, zero, 1-t, zero, zero, t]
        M = np.diag([2.,2.,2.,3.,1.,1.])
        for density, shape in [(2.,displacement),(.12,pitch),(.24,yaw)]:
            M += 2*density*np.array([[(f*g).integ()(1) for g in shape] for f in shape])
        strain = np.column_stack((-np.array([[1,2,0],[0,1,0],[0,0,1]]), np.eye(3)))
        compliance = np.array([[8/300+2/300,.02,0],[.02,.02,0],[0,0,1/30]])
        K = np.diag([400.,600.,800.,0.,0.,0.])+strain.T @ np.linalg.solve(compliance,strain)
        C = np.diag([4.,8.,8.,0.,0.,0.])
        F = np.array([0.,0.,0.,1.,.4,.3])-M @ [.2,0.,.1,.2,0.,.1]
        s = 2j*np.pi
        q = np.linalg.solve(K+s*C+s*s*M,F)
        response, = solve(distributed())["motion"]["samples"][0]["perturbation"]["drives"]

        def check(row, ref):
            measured = np.array(row["pose_m_rad"])[:,[0,4,5]].ravel()
            np.testing.assert_allclose(measured, ref, rtol=1e-9, atol=1e-12)
            self.assertAlmostEqual(row["beams"]["tip"]["force_on_tip_N"][0],
                                   -np.linalg.solve(compliance, strain @ ref)[0], 10)
        check(response["real"], q.real)
        check(response["imag"], q.imag)

        def rhs(t,y):
            q,v = np.split(y,2)
            return np.r_[v, np.linalg.solve(M,F-K @ q-C @ v)]

        ref = solve_ivp(rhs,[0,.3],[0.]*9+[.05,.01,-.04],method="DOP853",
                        rtol=1e-12,atol=1e-14)
        check(response["step"][-1], ref.y[:6,-1])

    def test_invalid(self):
        for option in (dict(shear_N=0.),dict(line_mass_kg_m=-1.),dict(rotary_kg_m=.1)):
            case = instrument()
            case["stages"][1]["beam"].update(option)
            with self.assertRaises(ValueError):
                solve(case)
