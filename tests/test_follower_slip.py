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
