import unittest
import numpy as np

from os_physics import solve, stage_return
from test_stage_reaction import job


def warm():
    data = job(1)
    motion = data["stage"]["motion"]
    del motion["servos"]
    motion["times_s"][-1] = 1e-5
    motion["max_step_s"] = 1e-6
    motion["initial"].update(zone_J=dict(shoe=1e-8),velocity_m_rad_s=[[.01]+[0]*5])
    law = dict(zone="shoe", reference_K=300.,half_rise_K=1.)
    zone = dict(initial_K=300.,capacity_J_K=1e-8,conductance_W_K=0.,brakes=dict(legacy=1.))
    motion.update(brake=dict(stage="X",point_m=[0,0,.015],static_N=1.,kinetic_N=.1,
                             thermal_fade=law),power_W=0.,
                  thermal=dict(initial_K=300.,capacity_J_K=1.,brake_zones=dict(shoe=zone)))
    return data


class Fade(unittest.TestCase):
    @unittest.expectedFailure
    def test_coarse_equation(self):
        self.check_equation(25e-6)  # #2834

    def test_equation(self):
        self.check_equation(1e-6)

    def check_equation(self, step):
        # With all friction heating the shoe, integrate (1+theta)dtheta over slip.
        stage = warm()["stage"]
        stage["motion"]["max_step_s"] = step
        rows = solve(stage)["motion"]["samples"]
        for row in rows:
            x = row["pose_m_rad"][0][0]
            theta = np.sqrt(4+2*.1*x/1e-8)-1
            self.assertAlmostEqual(row["brake_zones"]["shoe"]["temperature_K"],300+theta,10)
            self.assertAlmostEqual(row["brake"]["kinetic_N"],.1/(1+theta),12)
            self.assertLess(abs(row["thermal_imbalance_J"]),1e-18)

    def test_cycle(self):
        data = warm()
        settings = dict(job=data,cycles=2,epsilon=.001,
                        scales={"stage/motion/initial/zone_J/shoe":1e-8,
                                "stage/motion/initial/velocity_m_rad_s/0/0":.01})
        first,last = stage_return.solve(**settings)["samples"]
        self.assertGreater(last["transition"][1][0],first["transition"][1][0])
        self.assertGreater(first["transition"][1][0],0)
        self.assertLess(last["directional_split"],.001)
        paths = stage_return._coordinates(data,dict(pose_m_rad=1.,velocity_m_rad_s=1.,
            relative_m=1.,velocity_m_s=1.,temperature_K=1.,stored_J=1.,zone_J=1.))
        self.assertIn("stage/motion/initial/zone_J/shoe",paths)

    @unittest.expectedFailure
    def test_coarse_cooling(self):
        self.check_cooling(25e-6)  # #2834

    def test_cooling(self):
        self.check_cooling(1e-6)

    def check_cooling(self, step):
        stage = warm()["stage"]
        stage["motion"]["max_step_s"] = step
        stage["motion"]["initial"]["velocity_m_rad_s"] = [[0]*6]
        stage["motion"]["thermal"]["brake_zones"]["shoe"]["conductance_W_K"] = .001
        end = solve(stage)["motion"]["samples"][-1]
        excess = (np.exp(-1.00000001)+1e-8)/(1+1e-8)
        self.assertAlmostEqual(end["brake"]["static_N"],1/(1+excess),10)
