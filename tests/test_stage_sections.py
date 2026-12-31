"""Transmitted wrenches, including distributed loads and inertia."""
from copy import deepcopy
import unittest

import numpy as np
from os_physics import solve
from test_stage_distributed import distributed


def segmented(n=4, frequency=17.):
    case = distributed()
    del case["motion"]
    mount, tip = case["stages"]
    stages = [mount]
    for j in range(n):
        part = deepcopy(tip)
        z = 2*j/n
        part["centre_m"] = [0.,0.,z+2/n]
        if j+1 < n:
            part.update(name=f"station{j+1}", mass_kg=0., inertia_kg_m2=[0.]*3)
        part["beam"].update(root_m=[0.,0.,z], tip_m=part["centre_m"], cuts_m=[0.,1/n,2/n])
        stages.append(part)
    case.update(stages=stages, travel_m=[[0.]*(n+1)],
                harmonic=[dict(frequency_Hz=frequency,
                               floor_m={k:[[0.]*3]*2 for k in mount["pads"]},
                               forces=[dict(stage="tip", point_m=[0.,0.,2.],
                                            force_N=[[0.,0.,1.],[0.]*3])])])
    return case


def wrench(row, name, index):
    section = row["beams"][name]["sections"][index]
    return np.r_[section["force_on_outboard_N"],section["moment_on_outboard_Nm"]]


class Sections(unittest.TestCase):
    def test_static(self):
        case = segmented(2)
        case["stages"][-1]["centre_m"] = [0.,0.,2.1]
        case["gravity_m_s2"][0] = 1.
        # Applied line load is z N/m along x in addition to 2 N/m gravity.
        for j, part in enumerate(case["stages"][1:]):
            part["beam"]["load_N_m"] = [[j,0.,0.],[j+1,0.,0.]]
            part["beam"]["EI_Nm2"] *= j+1
        row = solve(case)["positions"][0]["static"]
        for j,name in enumerate(["station1","tip"]):
            for index in range(3):
                x = j + index/2
                h = 2-x
                force = 3 + (2+x)*h + h**2/2
                moment = 3*(h+.1) + (2+x)*h**2/2 + h**3/3
                np.testing.assert_allclose(wrench(row,name,index),
                                           [-force,0.,0.,0.,-moment,0.],atol=1e-11)

    def test_inertia(self):
        case = distributed()
        case["stages"][1]["beam"]["cuts_m"] = [0.,2.]
        drive, = solve(case)["motion"]["samples"][0]["perturbation"]["drives"]
        for row in [drive["real"],drive["imag"],*drive["step"]]:
            accel = np.array(row["absolute_m_s2_rad_s2"])[1]
            applied = np.array([1.,0.,0.,0.,.4,.3])*(row is not drive["imag"])
            np.testing.assert_allclose(wrench(row,"tip",1),[3,3,3,1,1,1]*accel-applied,
                                       atol=2e-10)

    def test_waves(self):
        # Exact rod with end masses. Transfer (displacement, axial tension)
        # from a sprung, damped root to a harmonically forced end.
        w = 2*np.pi*17
        k = w*np.sqrt(2/1e4)
        impedance = 600+8j*w-2*w*w
        def field(z):
            c, s = np.cos(k*z), np.sin(k*z)
            return c+s*impedance/(1e4*k), impedance*c-1e4*k*s
        u, tension = field(2.)
        scale = 1/(tension-3*w*w*u)
        exact = -scale*field(1.)[1]
        errors = []
        for n in (2,4,8,16):
            row = solve(segmented(n))["positions"][0]["harmonic"][0]
            mid = f"station{n//2}"
            result = wrench(row["real"],mid,2)[2]+1j*wrench(row["imag"],mid,2)[2]
            errors.append(abs(result-exact))
        self.assertLess(errors[-1], .01*abs(exact))
        for a,b in zip(errors,errors[1:]):
            self.assertLess(b,.35*a)

    def test_history(self):
        case = segmented(3)
        # History is incremental. Static weight and applied line force
        # must not appear in a motionless history sample.
        case["gravity_m_s2"][0] = 1.
        case["stages"][1]["beam"]["load_N_m"] = [[0.,1.,0.],[2.,1.,0.]]
        case["history"] = dict(times_s=[0.,.01,.02,.03], floor_m={
            k:[[0.]*3,[0.]*3,[.003,0.,.001],[.001,0.,.001]]
            for k in case["stages"][0]["pads"]})
        rows = solve(case)["positions"][0]["history"]["samples"]
        np.testing.assert_allclose(wrench(rows[1],"station1",0),0.,atol=1e-12)
        self.assertGreater(np.linalg.norm(wrench(rows[2],"station1",0)), .01)
        for row in rows:
            for left,right in [("station1","station2"),("station2","tip")]:
                np.testing.assert_allclose(wrench(row,left,2),wrench(row,right,0),atol=2e-12)

    def test_moving(self):
        case = segmented(2)
        case["gravity_m_s2"][0] = 1.
        case["stages"][0]["axis"] = [1.,0.,0.]
        case["stages"][1]["beam"]["load_N_m"] = [[0.,0.,0.],[2.,0.,0.]]
        del case["harmonic"]
        # Nominal translation from rest with constant acceleration 1 m/s².
        case["travel_m"].append([.005,0.,0.])
        case["motion"] = dict(times_s=[0.,.1],velocity_m_s=[[0.]*3,[.1,0.,0.]],
                              max_step_s=.001)
        rows = solve(case)["motion"]["samples"]
        # Seated equilibrium persists in the inertial frame until deflection develops.
        np.testing.assert_allclose(wrench(rows[0],"station1",0),
                                   [-8.,0.,0.,0.,-10.-2/3,0.],atol=1e-10)
        for row in rows:
            np.testing.assert_allclose(wrench(row,"station1",2),wrench(row,"tip",0),atol=2e-11)

    def test_reject(self):
        for spec in [dict(cuts_m=[-.1]),dict(cuts_m=[3.]),dict(load_N_m=[1.,2.,3.])]:
            case = segmented(2)
            case["stages"][1]["beam"].update(spec)
            with self.assertRaises(ValueError):
                solve(case)
        case = segmented(2)
        for stage in case["stages"][1:]:
            stage["beam"]["rotary_kg_m"] = 0.
        with self.assertRaisesRegex(ValueError, "rotary"):
            solve(case)
