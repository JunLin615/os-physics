import unittest
import json

import numpy as np

from os_physics import examples, solve


def case():
    job = examples.load("stage_motion")
    stage = job["stages"][0]
    for pad in stage["pads"].values():
        pad["point_m"][2] = .015
        pad.update(gap_z_m=0., damping_Ns_m=[0]*3)
    brake = dict(stage="X", pads=list(stage["pads"]), mu=.2, transition_m_s=.001,
                 command=[1., .5, 0.])
    job.update(stages=[stage], probes={}, sight=None, travel_m=[[0.]]*3,
               motion=dict(times_s=[0., 1e-5, 2e-5], velocity_m_s=[[0.]]*3, max_step_s=2e-6,
                           thermal=dict(capacity_J_K=.001, initial_K=300.),
                           pad_brakes=dict(bank=brake),
                           initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                                        velocity_m_rad_s=[[0, 0, 0, 0, 0, 1.]])))
    return job


class Distributed(unittest.TestCase):
    def test_pure_yaw(self):
        job = case()
        result = solve(job)["motion"]
        # Each pad has 2.5 N normal, 80 mm radius and tangential slip.
        # I theta'' + 4 k r² theta = -T (1 - t/d).
        inertia = job["stages"][0]["inertia_kg_m2"][2]
        w = np.sqrt(1e7*.08**2/inertia)
        d = 2e-5
        for row in result["samples"]:
            bank = row["pad_brakes"]["bank"]
            t = row["time_s"]
            np.testing.assert_allclose(bank["force_N"], [0]*3, atol=1e-13)
            self.assertAlmostEqual(bank["yaw_Nm"], -.16*(1-t/d), places=12)
            omega = np.cos(w*t) - .16/inertia*(np.sin(w*t)/w - (1-np.cos(w*t))/(d*w*w))
            self.assertAlmostEqual(row["velocity_m_rad_s"][0][-1], omega, places=12)
            self.assertAlmostEqual(bank["loss_W"], -bank["yaw_Nm"]*omega)
            self.assertAlmostEqual(bank["loss_J"], row["loss_J"])
            self.assertAlmostEqual(row["temperature_K"], 300+1000*bank["loss_J"])
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_groups_restart(self):
        job = case()
        m = job["motion"]
        m["initial"]["velocity_m_rad_s"][0] = [1, 0, 0, 0, 0, 0]
        bank = m["pad_brakes"]["bank"]
        bank["pads"] = ["0", "1"]
        m["pad_brakes"]["other"] = dict(bank, pads=["2", "3"], command=[.25]*3)
        full = solve(job)["motion"]["samples"]
        a, b = (full[0]["pad_brakes"][k] for k in ("bank", "other"))
        self.assertAlmostEqual(a["yaw_Nm"], -.048)
        self.assertAlmostEqual(b["yaw_Nm"], .012)
        first = json.loads(json.dumps(job))
        first["travel_m"].pop()
        for key in ("times_s", "velocity_m_s"):
            first["motion"][key].pop()
            m[key].pop(0)
        for name, law in m["pad_brakes"].items():
            first["motion"]["pad_brakes"][name]["command"].pop()
            law["command"].pop(0)
        job["travel_m"].pop(0)
        del m["initial"]
        m["restart"] = json.loads(json.dumps(solve(first)["motion"]["restart"], sort_keys=True))
        self.assertEqual(solve(job)["motion"]["samples"][-1], full[-1])
        bank["command"][0] = .8
        with self.assertRaisesRegex(ValueError, "restart"):
            solve(job)

    def test_conflicting(self):
        job = case()
        bank = job["motion"]["pad_brakes"]["bank"]
        bank["command"][0] = -1.
        with self.assertRaisesRegex(ValueError, "command"):
            solve(job)
        bank["command"][0] = 1.
        bank["pads"].append("1")
        with self.assertRaisesRegex(ValueError, "distinct"):
            solve(job)


def locked():
    job = case()
    m = job["motion"]
    m["initial"]["velocity_m_rad_s"][0] = [0]*6
    m["servos"] = dict(x=dict(stage="X", point_m=[0, 0, .015], kp_N_m=1e6,
                               kd_Ns_m=0., limit_N=10., trim_m=2e-6))
    m["pad_brakes"]["bank"] = dict(stage="X", pads=list(job["stages"][0]["pads"]),
                                   lock=dict(static_mu=.4, kinetic_mu=.1),
                                   command=[1., 1., 1.])
    return job


class PadLock(unittest.TestCase):
    def test_hold(self):
        result = solve(locked())["motion"]
        for row in result["samples"]:
            bank = row["pad_brakes"]["bank"]
            self.assertAlmostEqual(bank["force_N"][0], -2.)
            self.assertAlmostEqual(bank["yaw_Nm"], 0.)
            self.assertEqual(bank["loss_J"], 0.)
            for p in row["pads"]["X"].values():
                self.assertTrue(p["lock"]["sticking"])
                self.assertAlmostEqual(p["lock"]["force_N"], -.5)

    def test_release(self):
        job = locked()
        m = job["motion"]
        m["controller"] = dict(period_s=1e-5, delay_steps=1, extra_delay_s=2e-6)
        m["servos"]["x"]["trim_m"] = 6e-6
        result = solve(job)["motion"]
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertEqual(event["event"], "breakaway")
            self.assertAlmostEqual(event["time_s"], 12e-6, places=15)
        end = result["samples"][-1]
        self.assertAlmostEqual(end["pad_brakes"]["bank"]["force_N"][0], -1.)
        self.assertGreater(end["loss_J"], 0.)
        self.assertAlmostEqual(end["pad_brakes"]["bank"]["loss_J"], end["loss_J"], places=15)
        self.assertLess(abs(result["imbalance_J"]), 1e-13)

    def test_reducing_command(self):
        job = locked()
        bank = job["motion"]["pad_brakes"]["bank"]
        bank["command"] = [1., .25, 0.]
        result = solve(job)["motion"]
        self.assertEqual(len(result["events"]), 4)
        for event in result["events"]:
            self.assertAlmostEqual(event["time_s"], 1e-5*2/3, places=15)
        bank["command"] = [0.]*3
        end = solve(job)["motion"]["samples"][-1]
        self.assertGreater(end["pose_m_rad"][0][0], 0.)
        self.assertEqual(end["pad_brakes"]["bank"]["force_N"], [0.]*3)
