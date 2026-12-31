"""Independent end-flexibility and two-inertia dynamics."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve
from test_stage_spectrum import fixture


def instrument():
    job = fixture()
    beam = dict(root_m=[0.,0.,0.],tip_m=[0.,0.,2.],EA_N=1e4,EI_Nm2=100.,GJ_Nm2=60.)
    job["stages"].append(dict(name="tip", mass_kg=3., inertia_kg_m2=[1.]*3,
                              centre_m=beam["tip_m"], pads={},beam=beam))
    job["travel_m"] = [[0.,0.]]*2
    drive = dict(frequency_Hz=1., times_s=[0.,.01,.1,.3],
                 load_N_Nm=[[0.]*6,[1.,0.,0.,0.,.4,.3]],
                 base_m_s2=[.2,0.,0.], angular_rad_s2=[0.,0.,.1],
                 initial=dict(velocity_m_rad_s=[[0.]*6,[.05,0.,0.,0.,.01,-.04]]))
    job["motion"] = dict(times_s=[0.,.01],velocity_m_s=job["travel_m"],
                         max_step_s=.001,perturbation=dict(drives=[drive]))
    return job


class Response(unittest.TestCase):
    def test_beam(self):
        response, = solve(instrument())["motion"]["samples"][0]["perturbation"]["drives"]
        # Root x, pitch, yaw followed by tip x, pitch, yaw. The tip
        # compliance maps shear and end couple to deflection and slope.
        mass = np.diag([2.,2.,2.,3.,1.,1.])
        compliance = np.array([[8/3,2,0],[2,2,0],[0,0,100/30]])/100
        strain = np.column_stack((-np.array([[1,2,0],[0,1,0],[0,0,1]]),
                                  np.eye(3)))
        traction = -np.linalg.solve(compliance,strain)
        stiffness = np.diag([400.,600.,800.,0.,0.,0.])-strain.T @ traction
        damping = np.diag([4.,8.,8.,0.,0.,0.])
        base = np.array([.2,0.,.1]*2)
        force = np.array([0.,0.,0.,1.,.4,.3])-mass @ base

        def check(row,q,v,a):
            for key, value in zip(("pose_m_rad","velocity_m_rad_s","absolute_m_s2_rad_s2"),
                                  (q,v,a)):
                np.testing.assert_allclose(np.array(row[key])[:,[0,4,5]].ravel(),value,
                                           rtol=2e-9,atol=2e-11)
            beam = row["beams"]["tip"]
            measured = [beam["force_on_tip_N"][0],*beam["moment_on_tip_Nm"][1:]]
            np.testing.assert_allclose(measured,traction @ q,rtol=2e-9,atol=2e-11)
            np.testing.assert_allclose(beam["relative_rotation_rad"][1:],(strain @ q)[1:],
                                       rtol=2e-9,atol=2e-11)

        s = 2j*np.pi
        q = np.linalg.solve(stiffness+s*damping+s*s*mass,force)
        for part in ("real","imag"):
            check(response[part],*(getattr(z,part) for z in (q,s*q,base+s*s*q)))

        def rhs(t,y):
            q,v = np.split(y,2)
            return np.r_[v,np.linalg.solve(mass,force-stiffness @ q-damping @ v)]

        times = [row["time_s"] for row in response["step"]]
        sol = solve_ivp(rhs,[0,times[-1]],[0.]*9+[.05,.01,-.04],
                        method="DOP853",rtol=1e-12,atol=1e-14,t_eval=times)
        for row,y in zip(response["step"],sol.y.T,strict=True):
            check(row,y[:6],y[6:],base+rhs(None,y)[6:])

        # Apply the effective force to the original time marcher.
        case = instrument()
        motion = case["motion"]
        del motion["perturbation"]
        wrench = np.zeros((2,6))
        wrench[:,[0,4,5]] = force.reshape(2,3)
        motion.update(times_s=times,initial=dict(pose_m_rad=[[0.]*6]*2,
                      velocity_m_rad_s=[[0.]*6,[.05,0.,0.,0.,.01,-.04]]),
                      wrench_N_Nm=wrench.tolist(),velocity_m_s=[[0.,0.]]*len(times))
        case["travel_m"] = [[0.,0.]]*len(times)
        for row,y in zip(solve(case)["motion"]["samples"],sol.y.T,strict=True):
            q = y[:6]
            beam = row["beams"]["tip"]
            np.testing.assert_allclose(beam["moment_on_tip_Nm"][1:],(traction @ q)[1:],
                                       rtol=2e-8,atol=2e-11)
            self.assertAlmostEqual(beam["strain_energy_J"],-.5*(strain @ q) @ (traction @ q),10)
