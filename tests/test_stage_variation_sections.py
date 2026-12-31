"""Fixed-clock directional loads on distributed beams."""
from copy import deepcopy
import unittest

import numpy as np

from os_physics import solve
from test_stage_sections import segmented, wrench


def driven():
    case = segmented(2)
    del case["harmonic"]
    case["gravity_m_s2"][0] = 1.
    case["stages"][1]["beam"]["load_N_m"] = [[0.,1.,0.],[2.,0.,0.]]
    case["stages"][0]["axis"] = [1.,0.,0.]
    case["travel_m"].append([.00005,0.,0.])
    drive = dict(frequency_Hz=17.,cos_N_Nm=[[0.]*6]*2+[[1.,0.,0.,0.,.4,.3]],
                 sin_N_Nm=[[0.]*6]*2+[[0.,2.,1.,0.,0.,0.]])
    case["motion"] = dict(times_s=[0.,.01],velocity_m_s=[[0.]*3,[.01,0.,0.]],
                          max_step_s=.001,variation=dict(harmonics=[drive]))
    return case


class VariationSections(unittest.TestCase):
    def test_harmonic(self):
        for row in solve(driven())["motion"]["samples"]:
            var = row["variation"]
            angle = 2*np.pi*17*row["time_s"]
            external = np.cos(angle)*np.array([1.,0.,0.,0.,.4,.3])
            external += np.sin(angle)*np.array([0.,2.,1.,0.,0.,0.])
            acc = np.array(var["absolute_m_s2_rad_s2"])[2]
            np.testing.assert_allclose(wrench(var,"tip",2),
                                       acc*[3,3,3,1,1,1]-external,atol=2e-11)
            np.testing.assert_allclose(wrench(var,"tip",0),wrench(var,"station1",2),
                                       atol=2e-11)

    def test_trajectories(self):
        job = driven()
        direction = np.zeros((3,6))
        direction[2] = [.01,.002,0.,.005,0.,.01]
        job["motion"]["variation"] = dict(velocity_m_rad_s=direction.tolist())
        job["motion"]["initial"] = dict(velocity_m_rad_s=np.zeros_like(direction).tolist(),
                                        pose_m_rad=np.zeros_like(direction).tolist())
        result = solve(job)["motion"]["samples"]
        def trial(scale):
            case = deepcopy(job)
            del case["motion"]["variation"]
            case["motion"]["initial"]["velocity_m_rad_s"] = (scale*direction).tolist()
            return solve(case)["motion"]["samples"]
        for row, plus, minus in zip(result,trial(.01),trial(-.01),strict=True):
            for name in ("station1","tip"):
                for cut in range(3):
                    expected = 50*(wrench(plus,name,cut)-wrench(minus,name,cut))
                    np.testing.assert_allclose(wrench(row["variation"],name,cut),expected,
                                               atol=2e-10)

    def test_held_servo_and_wall_branch(self):
        job = driven()
        m = job["motion"]
        direction = np.zeros((3,6))
        direction[0,0] = .001
        m.update(variation=dict(pose_m_rad=direction.tolist()),
                 initial=dict(velocity_m_rad_s=np.zeros_like(direction).tolist(),
                              pose_m_rad=np.zeros_like(direction).tolist()),
                 servos=dict(x=dict(stage="mount",point_m=[0.]*3,kp_N_m=1e3,
                                    kd_Ns_m=5.,limit_N=2.,trim_m=0.)),
                 controller=dict(period_s=.002,delay_steps=0))
        def trial(scale):
            case = deepcopy(job)
            del case["motion"]["variation"]
            case["motion"]["initial"]["pose_m_rad"] = (scale*direction).tolist()
            return solve(case)["motion"]["samples"]
        for row, plus, minus in zip(solve(job)["motion"]["samples"],trial(.01),trial(-.01),strict=True):
            expected = 50*(wrench(plus,"station1",0)-wrench(minus,"station1",0))
            np.testing.assert_allclose(wrench(row["variation"],"station1",0),expected,atol=2e-10)

        # The positive force probe reaches past the open wall at time zero.
        # The local derivative stays on the nominal unloaded branch.
        first = solve(job)["motion"]["samples"][0]["variation"]
        m["walls"] = dict(stop=dict(stage="mount",point_m=[0.]*3,sign=1,
                                    gap_m=2e-7,stiffness_N_m=1e4,damping_Ns_m=10.))
        wall = solve(job)["motion"]["samples"][0]["variation"]
        self.assertEqual(first,wall)
