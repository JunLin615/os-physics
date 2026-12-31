import unittest
import numpy as np

from os_physics import solve, stage_return
from test_pad_brakes import combined_job
from test_stage_fade import warm
from test_stage_plastic import plastic_case
from test_stage_reaction import job


def wear():
    data = warm()
    motion = data["stage"]["motion"]
    del motion["brake"]["thermal_fade"]
    motion["brake"].update(half_capacity_J=1e-8, prior_work_J=1e-8)
    return dict(job=data, cycles=2, epsilon=.001,
                scales={"stage/motion/brake/prior_work_J":1e-8,
                        "stage/motion/initial/velocity_m_rad_s/0/0":.01})


def track():
    data = job(1)
    data["stage"] = plastic_case()
    motion = data["stage"]["motion"]
    motion["power_W"] = 0.
    data["stage"]["travel_m"].pop()
    motion.update(times_s=[0., 1e-6], velocity_m_s=[[0.],[0.]])
    plate = motion["thermal"]["brake_tracks"]["plate"]
    plate.update(shape=[1,1,1], plastic_m=[[[-1e-6,0.]]])
    return dict(job=data, cycles=1, epsilon=.001, event_times=True,
                scales={"stage/motion/thermal/brake_tracks/plate/plastic_m/0/0/0":1e-6})


class Work(unittest.TestCase):
    def test_work(self):
        data = wear()
        stage = data["job"]["stage"]
        for row in solve(stage)["motion"]["samples"]:
            # Integrate (1+W/H)dW = F0 dx starting at W=H.
            x = row["pose_m_rad"][0][0]
            expected = 1e-8*(np.sqrt(4+2*.1*x/1e-8)-1)
            self.assertAlmostEqual(row["brake"]["cumulative_work_J"], expected, 18)
            self.assertAlmostEqual(row["loss_J"], expected-1e-8, 18)
            self.assertLess(abs(row["thermal_imbalance_J"]),1e-18)
        first, last = stage_return.solve(**data)["samples"]
        self.assertGreater(last["transition"][1][0],first["transition"][1][0])
        self.assertGreater(first["transition"][1][0],0)
        self.assertLess(last["transition"][0][0],first["transition"][0][0])
        stage["motion"]["brake"]["prior_work_J"] = -1.
        with self.assertRaisesRegex(ValueError, "prior_work_J"):
            solve(stage)

    def test_pair_and_pad(self):
        stage = combined_job()
        motion = stage["motion"]
        for law in motion["brakes"].values():
            law.update(half_capacity_J=1e-6)
        motion["brakes"]["c"]["prior_work_J"] = 1e-6
        bank = motion["pad_brakes"]["bank"]
        bank.update(half_capacity_J=1e-6, prior_work_J=[0.,1e-6,2e-6,3e-6])
        motion["servos"]["x"]["trim_m"] = 1e-5
        first, *_, last = solve(stage)["motion"]["samples"]
        self.assertEqual(first["brake_pairs"][0]["static_N"],1.)
        self.assertEqual(first["pads"]["X"][bank["pads"][1]]["lock"]["static_N"],.5)
        disk = last["brakes"]["c"]["cumulative_work_J"]
        shoe = last["brakes"]["b"]["cumulative_work_J"]
        pads = last["pad_brakes"]["bank"]["cumulative_work_J"]
        self.assertAlmostEqual(disk+shoe+sum(pads)-7e-6,last["loss_J"],18)
        self.assertGreater(last["loss_J"],0.)
        motion["brakes"]["a"]["prior_work_J"] = 1e-6
        with self.assertRaisesRegex(ValueError, "shared"):
            solve(stage)

    def test_coordinates(self):
        scales = dict(pose_m_rad=1.,velocity_m_rad_s=1.,relative_m=1.,
                      velocity_m_s=1.,temperature_K=1.,stored_J=1.)
        paths = stage_return._coordinates(track()["job"],
            dict(scales,track_K=1.,track_centre_m=1e-6,plastic_m=1e-6))
        self.assertEqual(sum("/plastic_m/" in k for k in paths),2)
        data = wear()
        paths = stage_return._coordinates(data["job"],
            dict(scales,zone_J=1e-8,prior_work_J=1e-8))
        self.assertIn("stage/motion/brake/prior_work_J",paths)

    def test_track(self):
        data = track()
        stage = data["job"]["stage"]
        first, *_, last = solve(stage)["motion"]["samples"]
        def face(row):
            return row["brake_tracks"]["plate"]["elastic"]
        self.assertEqual(face(first)["plastic_m"],[[[-1e-6,0.]]])
        self.assertEqual(face(first)["plastic_J"],0.)
        self.assertGreater(face(last)["plastic_J"],0.)
        row, = stage_return.solve(**data)["samples"]
        self.assertEqual(sum(e["identity"][0]=="plastic_track" for e in row["events"]),1)
        self.assertAlmostEqual(row["transition"][0][0], 1., places=6)
        self.assertGreater(row["scaled_state"][0],-1.)
