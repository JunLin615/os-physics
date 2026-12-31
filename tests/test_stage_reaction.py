import unittest
import numpy as np
from os_physics import stage_base, stage_reaction, solid_pulse
from test_stage_servo import carriage


def job(count=4):
    stage = carriage()
    stage["gravity_m_s2"] = [0]*3
    times = np.linspace(0,.00025,count+1)
    stage["travel_m"] = [[0]]*len(times)
    stage["motion"].update(times_s=times.tolist(),velocity_m_s=[[0]]*len(times),
                           initial=dict(pose_m_rad=[[0]*6],velocity_m_rad_s=[[.0001]+[0]*5]))
    # V=1/6, unit mass centred on the carriage. Only one z DOF free.
    x = np.vstack((np.zeros(3),np.eye(3)))-.25+[0,0,.015]
    structure = dict(frame="bench",nodes_m=x.tolist(),tetrahedra=[[0,1,2,3]],
                     fixed=list(range(11)), material_ids=[0],
                     materials=[dict(rho_kg_m3=6,E_Pa=1e7,nu=0,
                                     conductivity_W_mK=1.,capacity_J_m3K=100.)])
    mount = dict(structure=structure,thermal=dict(initial_K=[300]*4,reference_K=300))
    return dict(stage=stage,name="X",mount=mount)


class Reaction(unittest.TestCase):
    def test_mass(self):
        # 2x'' + 8000x' + 16e6 x = 6, v0 = 1e-4.
        t = .00025
        x = 6/16e6
        exact = x+np.exp(-2000*t)*(-x*np.cos(2000*t)+(.0001/2000-x)*np.sin(2000*t))
        errors = []
        for n in (2,4,8):
            data = stage_reaction.coupled(**job(n))
            step = data["pulse"]["steps"][-1]
            u = step["inertial_m"][0][0]
            errors.append(abs(u-exact))
            self.assertAlmostEqual(u,data["intervals"][-1]["stage"]["samples"][-1]["pose_m_rad"][0][0],15)
            impulse = sum((r["end_s"]-r["start_s"])*r["wrench_N_Nm"][0] for r in data["intervals"])
            self.assertAlmostEqual(impulse,.0001-step["inertial_m_s"][0][0],12)
        self.assertLess(errors[-1],errors[0]/12)
        self.assertLess(errors[-1],1e-10)

    def test_clock(self):
        case = job(1)
        case["stage"]["motion"]["controller"] = dict(period_s=.0001,delay_steps=1,extra_delay_s=.00002)
        rows = stage_reaction.coupled(**case)["intervals"]
        np.testing.assert_allclose([r["end_s"] for r in rows],np.array([20,100,120,200,220,250])*1e-6)

    def test_initial_spin(self):
        case = job(1)
        case["stage"]["motion"]["initial"]["velocity_m_rad_s"][0][5] = .01
        pulse = stage_base.build(**case)
        out = solid_pulse.solve(**pulse)
        self.assertGreater(out["steps"][0]["inertial_m"][0][0],1e-7)
