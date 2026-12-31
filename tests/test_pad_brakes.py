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
