import unittest
from copy import deepcopy

import numpy as np

from os_physics import solve
from test_stage_hot_return import hot
from test_stage_fade import warm


def example():
    stage = hot()["job"]["stage"]
    motion = stage["motion"]
    motion.update(variation=dict(brake_tracks=dict(plate=dict(
        temperature_K=[[[1.]], [[-1.]]], centre_m=[1e-5,0.]))))
    return stage


class TrackDirection(unittest.TestCase):
    def test_isolated(self):
        stage = example()
        row = solve(stage)["motion"]["samples"][-1]
        field = row["variation"]["brake_tracks"]["plate"]
        decay = np.exp(-2*10/.001*1e-5)
        np.testing.assert_allclose(np.ravel(field["temperature_K"]),[decay,-decay],atol=1e-9)
        np.testing.assert_allclose(field["centre_m"],[1e-5,0.],atol=1e-14)

    def test_footprint(self):
        stage = example()
        motion = stage["motion"]
        plate = motion["thermal"]["brake_tracks"]["plate"]
        plate.update(friction_factor=dict(K=[295.,305.],values=[.5,1.5]))
        motion["variation"] = dict(brake_tracks=dict(plate=dict(centre_m=[1e-5,0.])))
        value = solve(stage)["motion"]["samples"][-1]["variation"]["brake_loss_J"]["legacy"]
        self.assertLess(value,0.)
        def sample(step):
            trial = deepcopy(stage)
            m = trial["motion"]
            del m["variation"]
            m["thermal"]["brake_tracks"]["plate"]["centre_m"][0] += step*1e-5
            return solve(trial)["motion"]["samples"][-1]["brake"]["loss_J"]
        np.testing.assert_allclose(value,(sample(.002)-sample(-.002))/.004,rtol=1e-5,atol=0.)

    def test_zone(self):
        stage = warm()["stage"]
        motion = stage["motion"]
        motion["initial"]["velocity_m_rad_s"] = [[0]*6]
        motion["thermal"]["brake_zones"]["shoe"]["conductance_W_K"] = .001
        motion["variation"] = dict(zone_K=dict(shoe=1.))
        last = solve(stage)["motion"]["samples"][-1]["variation"]
        self.assertAlmostEqual(last["zone_K"]["shoe"],(np.exp(-1.00000001)+1e-8)/(1+1e-8),8)
        motion["variation"] = dict(zone_K=dict(other=1.))
        with self.assertRaisesRegex(ValueError,"zone_K"):
            solve(stage)

    def test_winding(self):
        from test_stage_servo import carriage
        stage = carriage()
        motion = stage["motion"]
        servo = motion["servos"]["x"]
        coil = dict(capacity_J_K=.001, conductance_W_K=1.)
        servo.update(limit_N=4., motor=dict(force_N_A=2., resistance_ohm=1., winding=coil))
        motion.update(brake=dict(stage="X", point_m=servo["point_m"], static_N=7., kinetic_N=1.),
                      thermal=dict(initial_K=300., capacity_J_K=.001),
                      variation=dict(winding_K=dict(x=1.)))
        end = solve(stage)["motion"]["samples"][-1]
        self.assertAlmostEqual(end["variation"]["winding_K"]["x"],
                               .5*(1+np.exp(-2000*end["time_s"])),8)

    def test_plastic(self):
        from test_stage_work_return import track
        stage = track()["job"]["stage"]
        stage["motion"]["variation"] = dict(brake_tracks=dict(plate=dict(plastic_m=[[[1e-6,0.]]])))
        end = solve(stage)["motion"]["samples"][-1]
        anchor = end["variation"]["brake_tracks"]["plate"]["plastic_m"]
        self.assertAlmostEqual(anchor[0][0][0],1e-6,13)
