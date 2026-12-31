import json
import unittest

import numpy as np

from os_physics import examples, solve


def carriage():
    job = examples.load("stage_motion")
    stage = job["stages"][0]
    for pad in stage["pads"].values():
        pad.update(point_m=pad["point_m"][:2]+[.015], damping_Ns_m=[0]*3)
    servo = dict(stage="X", point_m=[0, 0, .015], kp_N_m=6e6,
                 kd_Ns_m=8000., limit_N=20., trim_m=1e-6)
    job.update(stages=[stage], probes={}, sight=None, travel_m=[[0]]*3,
               motion=dict(times_s=[0, .00025, .001], velocity_m_s=[[0]]*3,
                           servos=dict(x=servo), max_step_s=.000025))
    return job


class StageServo(unittest.TestCase):
    def test_step(self):
        # m=1, k=1e7 + 6e6, critical damping, step load 6 N.
        result = solve(carriage())["motion"]
        for row in result["samples"]:
            u = 4000*row["time_s"]
            x = 6/16e6*(1-(1+u)*np.exp(-u))
            v = 6/4000*u*np.exp(-u)
            control = row["servos"]["x"]
            self.assertAlmostEqual(control["position_m"], x, places=15)
            self.assertAlmostEqual(control["force_N"], 6-6e6*x-8000*v, places=9)
            self.assertAlmostEqual(control["work_J"], .5*(1e7*x*x+v*v), places=15)
        self.assertLess(abs(result["imbalance_J"]), 1e-15)

    def test_hot_lock(self):
        job = carriage()
        servo = job["motion"]["servos"]["x"]
        servo.update(encoder_m_K=-1e-6, trim_m=0., limit_N=5.)
        with self.assertRaisesRegex(ValueError, "needs thermal"):
            solve(job)
        # Locked until a 2 K bath step heats the encoder by 0.5 K.
        job["motion"].update(
            brake=dict(stage="X", point_m=servo["point_m"], static_N=3., kinetic_N=1.),
            thermal=dict(initial_K=300., capacity_J_K=.001,
                         baths=dict(hot=dict(temperature_K=302., conductance_W_K=1.))))
        result = solve(job)["motion"]
        self.assertEqual(result["events"][0]["event"], "breakaway")
        self.assertAlmostEqual(result["events"][0]["time_s"], -.001*np.log(.75), places=11)
        self.assertLess(abs(result["imbalance_J"]), 1e-12)
        self.assertLess(abs(result["samples"][-1]["thermal_imbalance_J"]), 1e-14)

    def test_saturation_and_restart(self):
        job = examples.load("stage_motion")
        job["motion"]["servos"] = dict(track=dict(stage="X", point_m=[0, 0, .015],
            kp_N_m=1e7, kd_Ns_m=1000., limit_N=2., encoder_m_K=1e-4))
        job["motion"]["thermal"] = dict(initial_K=300., capacity_J_K=.01)
        result = solve(job)["motion"]
        row = result["samples"][1]["servos"]["track"]
        self.assertTrue(row["saturated"])
        self.assertEqual(row["force_N"], -2.)
        last = result["samples"][-1]
        self.assertAlmostEqual(last["servos"]["track"]["encoder_bias_m"],
                               last["loss_J"]*.01, places=16)
        self.assertLess(abs(result["imbalance_J"]), 1e-11)
        saved = json.loads(json.dumps(result["restart"]))
        job["travel_m"] = [job["travel_m"][-1]]*2
        job["motion"].update(times_s=[.006, .007], velocity_m_s=[[0., 0.]]*2, restart=saved)
        self.assertEqual(solve(job)["motion"]["samples"][0], last)
        job["motion"]["servos"]["track"]["limit_N"] = 3.
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(job)
