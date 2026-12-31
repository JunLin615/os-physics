import json
from pathlib import Path
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics.follower_solid import solve


def problem(rigid=False):
    job = json.loads((Path(__file__).parents[1]/"studies/follower_slip.json").read_text())
    if rigid:
        for b in job["bodies"].values():
            b["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
    return job


class Friction(unittest.TestCase):
    def test_blocks(self):
        job = problem(True)
        # Suppress transfer between bodies only for the isolated heat-split check.
        job["pairs"][0].update(h_W_m2K=0., slope_W_KN=0.)
        start, slide, opened, back, switched = solve(**job)["history"]
        # Prescribed 3 um overclosure, 300 kPa pressure, 6 um yield extension.
        work = 6*(10-6)*1e-6
        c = slide["contact"]
        np.testing.assert_allclose(c["bodies"]["shoe"]["force_N"], [-6,0,30], atol=1e-9)
        self.assertAlmostEqual(c["slip_work_J"], work, places=14)
        for b, share in [("shoe", .3), ("left", .7)]:
            self.assertAlmostEqual(c["bodies"][b]["friction_J"], share*work, places=14)
            self.assertAlmostEqual(slide["bodies"][b]["stored_J"], share*work, places=11)
        for v in c["residual"].values():
            np.testing.assert_allclose(v, 0., atol=1e-12)
        self.assertAlmostEqual(back["contact"]["bodies"]["shoe"]["force_N"][0], -6/np.e)
        for row in start, opened, back, switched:
            self.assertEqual(row["contact"]["slip_work_J"], 0.)
        self.assertTrue(all(s["transport"] == "new" for s in switched["contact"]["samples"]))

    def test_spin_and_twist(self):
        job = problem(True)
        theta = 1e-4
        r = Rotation.from_rotvec([0,0,theta]).as_matrix()
        center = np.array([.005,.005,0])
        t = center-r @ center+[0,0,-3e-6]
        job["steps"] = job["steps"][:1]
        job["steps"].append(dict(dt_s=1, loads=dict(shoe=dict(rotation=r.tolist(),
                                                              translation_m=t.tolist()))))
        spin = Rotation.from_rotvec([.3,-.7,.8]).as_matrix()
        job["steps"].append(dict(dt_s=1, loads=dict(
            left=dict(rotation=spin.tolist()),
            shoe=dict(rotation=(spin @ r).tolist(), translation_m=(spin @ t).tolist()))))
        _, twist, rotated = solve(**job)["history"]
        m = twist["contact"]["bodies"]["shoe"]["moment_Nm"]
        # Torque from chord shear integrated over a square about its center.
        self.assertAlmostEqual(m[2], -1e10*np.sin(theta)*.01**4/6, places=12)
        np.testing.assert_allclose(rotated["contact"]["bodies"]["shoe"]["moment_Nm"],
                                   spin @ m, atol=1e-11)
        self.assertEqual(rotated["contact"]["slip_work_J"], 0.)

    def test_restart(self):
        job = problem()
        result = solve(**job)
        steps = job.pop("steps")
        restart = None
        for step, expected in zip(steps, result["history"], strict=True):
            row = solve(**job, steps=[step], restart=restart)
            restart = json.loads(json.dumps(row["restart"], allow_nan=False))
            self.assertEqual(row["history"], [expected])
            self.assertAlmostEqual(sum(b["stored_J"] for b in expected["bodies"].values()),
                                   expected["contact"]["slip_work_J"], places=10)
        self.assertEqual(restart, result["restart"])
        self.assertAlmostEqual(restart["cumulative_slip_J"], 1.3763964e-5, places=11)

    def test_invalid(self):
        job = problem()
        job["steps"][0]["loads"]["shoe"]["rotation"] = (-np.eye(3)).tolist()
        with self.assertRaisesRegex(ValueError, "rotation"):
            solve(**job)
        job["pairs"][0]["friction"]["heat_to_source"] = 1.1
        with self.assertRaisesRegex(ValueError, "fraction"):
            solve(**job)

    def test_travel(self):
        job = problem(True)
        first, *_, last = job.pop("steps")
        job["track_motion"] = True
        last.update(scans=4, event_s=.001)
        record = solve(**job, steps=[first,last])
        rows = record["history"][1:]
        self.assertTrue(any(r["contact"]["closed_m2"] == 0 for r in rows))
        # Two triangle-shaped area histories over the 20 mm crossing.
        integral = sum(r["travel"]["dt_s"]*r["contact"]["closed_m2"] for r in rows)
        self.assertAlmostEqual(integral, .5e-4, places=13)
        for key in ("entered_m2", "left_m2"):
            area = sum(e[key] for r in rows for e in r["travel"]["events"])
            self.assertAlmostEqual(area, 1e-4, places=13)
        self.assertTrue(all(r["travel"]["dt_s"] <= .001 for r in rows if r["travel"]["events"]))
        heat = sum(b["stored_J"] for r in rows for b in r["bodies"].values())
        work = record["restart"]["cumulative_slip_J"]
        self.assertAlmostEqual(heat, work, places=10)
        # Each sample loses up to one event interval of travel on each seat.
        self.assertLessEqual(abs(work-6*(.01-2*6e-6)), 2*6*.02*.001)
        state = solve(**job, steps=[first])["restart"]
        replay = solve(**job, steps=[last], restart=json.loads(json.dumps(state)))
        self.assertEqual(replay["history"], rows)
        self.assertEqual(replay["restart"], record["restart"])
        with self.assertRaisesRegex(ValueError, "exhausted"):
            solve(**job, steps=[dict(last, max_trials=4)], restart=state)

    def test_travel_rotation(self):
        job = problem(True)
        job.update(track_motion=True, steps=job["steps"][:1])
        R = Rotation.from_rotvec([0.,0.,.3]).as_matrix()
        job["steps"].append(dict(scans=4, event_s=.001, dt_s=1.,
            loads={name:dict(rotation=R.tolist(), translation_m=[0.,0.,-3e-6 if name=="shoe" else 0.])
                   for name in job["bodies"]}))
        result = solve(**job)
        self.assertEqual(len(result["history"]), 5)
        self.assertEqual(result["restart"]["cumulative_slip_J"], 0.)
