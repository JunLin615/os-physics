from copy import deepcopy
import json
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics import examples, follower_remesh, follower_solid


def example():
    job = examples.load("analysis/follower_slip")
    steps = job.pop("steps")
    for body in job["bodies"].values():
        body["fixed_axes"] = {"z-":[0,1,2],"z+":[0,1,2]}
    # Rotate the two unit square meshes about their own centers, flipping diagonals.
    rebuilt = deepcopy(job["geometry"])
    for name in ("left","shoe"):
        rebuilt["bodies"][name]["mesh"]["placement"] = dict(
            axes=[[0,1,0],[-1,0,0],[0,0,1]], origin_m=[.01,0,0], local_frame="block")
    return job, steps, rebuilt


class Transfer(unittest.TestCase):
    def test_slip(self):
        job, steps, rebuilt = example()
        state = follower_solid.solve(**job, track_motion=True, steps=steps[:2])["restart"]
        report = follower_remesh.remesh(**job, restart=state, rebuilt=rebuilt)
        json.dumps(report, allow_nan=False)
        rows = report["transfer"]
        self.assertAlmostEqual(sum(v["after_J"]-v["before_J"] for v in rows.values()), 0.)
        self.assertAlmostEqual(report["traction"]["shoe"]["after"]["force_N"][0], -6.)
        last = follower_solid.solve(**report["job"], steps=[steps[1]])
        self.assertAlmostEqual(last["restart"]["cumulative_slip_J"],24e-6, places=13)
        open_state = follower_solid.solve(**job, track_motion=True, steps=steps[:3])["restart"]
        with self.assertRaisesRegex(ValueError, "fully pressed"):
            follower_remesh.remesh(**job, restart=open_state, rebuilt=rebuilt)

    def test_twist(self):
        job, steps, rebuilt = example()
        theta = 1e-4
        r = Rotation.from_rotvec([0,0,theta]).as_matrix()
        c = np.array([.005,.005,0])
        twist = dict(dt_s=1., loads=dict(shoe=dict(rotation=r.tolist(),
                         translation_m=(c-r @ c+[0,0,-3e-6]).tolist())))
        state = follower_solid.solve(**job, track_motion=True, steps=[steps[0],twist])["restart"]
        report = follower_remesh.remesh(**job, restart=state, rebuilt=rebuilt)
        expected = -1e10*np.sin(theta)*.01**4/6
        for side in ("before","after"):
            self.assertAlmostEqual(report["traction"]["shoe"][side]["moment_Nm"][2], expected, places=12)
        last = follower_solid.solve(**report["job"], steps=[twist])["history"][-1]
        self.assertAlmostEqual(last["contact"]["bodies"]["shoe"]["moment_Nm"][2],expected,places=12)

    def test_installed_transfer(self):
        from os_physics import project
        for name,path,expected in (("cad_reshape","projected_J",-2.),
                                   ("follower_remesh","after/restart/cumulative_slip_J",24e-6)):
            job = examples.load("analysis/"+name)
            record = project.record(job,analysis=name,source="synthetic",revision="r",
                                    readings={path:dict(unit="J",absolute=0.)})
            self.assertTrue(project.replay(record)["within"])
            from os_physics.study import read
            self.assertAlmostEqual(read(project.run(job,name),path),expected,places=13)

    @unittest.expectedFailure  # #2670, absolute temperature round trip
    def test_absolute_round_trip(self):
        self.assertAlmostEqual(examples.solve("analysis/cad_reshape")["after_J"],-2.,places=13)


class Mixed(unittest.TestCase):
    def test_exit(self):
        job, steps, rebuilt = example()
        for gap in (1e-5, .01):
            steps[2]["loads"]["shoe"]["translation_m"][2] = gap
            r = follower_remesh.solve(**job, rebuilt=rebuilt, before=steps[:3],
                                       after=steps[3:4], mixed=True)
            json.dumps(r, allow_nan=False)
            report = r["mapping"]["traction"]["shoe"]
            self.assertAlmostEqual(report["after"]["unmapped_m2"], 0. if gap < .001 else 1e-4)
            self.assertAlmostEqual(report["carried_reference_m2"],1e-4,places=14)
            self.assertAlmostEqual(r["mapping"]["ledger"]["cumulative_slip_J"],24e-6,places=13)
            contact = r["after"]["history"][0]["contact"]
            self.assertAlmostEqual(contact["bodies"]["shoe"]["force_N"][0],-6/np.e)
            self.assertEqual(contact["slip_work_J"],0.)
            self.assertTrue(all(s["transport"]=="reentered" for s in contact["samples"]))

    def test_partial_and_split(self):
        job, steps, rebuilt = example()
        for split in (False, True):
            loads = dict(shoe=dict(translation_m=[.005,0,-3e-6]))
            if split:
                loads.update(right=dict(translation_m=[-.01,0,0]))
                job["pairs"][1]["friction"]["mu"] = .1
            seated = dict(dt_s=1.,loads=loads)
            moved = deepcopy(seated)
            moved["loads"]["shoe"]["translation_m"][0] += 1e-5
            continued = deepcopy(moved)
            continued["loads"]["shoe"]["translation_m"][0] += 1e-5
            r = follower_remesh.solve(**job, rebuilt=rebuilt, before=[seated,moved],
                                       after=[moved,continued], mixed=True)
            report = r["mapping"]["traction"]["shoe"]
            for side in ("before","after"):
                self.assertAlmostEqual(report[side]["unmapped_m2"], 0. if split else 5e-5)
                f = report[side]["partners"]
                self.assertAlmostEqual(f["left"]["pressed_m2"],5e-5,places=13)
                self.assertAlmostEqual(f["right"]["pressed_m2"],5e-5 if split else 0.,places=13)
                scale = 1. if side=="before" else 1.-report["fresh_pressed_reference_m2"]/(1.e-4 if split else 5.e-5)
                self.assertAlmostEqual(f["left"]["force_N"][0], -3*scale)
                self.assertAlmostEqual(f["right"]["force_N"][0], -1.5*scale if split else 0.)
            hold, slide = r["after"]["history"]
            self.assertAlmostEqual(hold["contact"]["slip_work_J"],0.,places=14)
            work = slide["contact"]["slip_work_J"]
            self.assertGreater(work,0.)
            self.assertAlmostEqual(sum(b["friction_J"] for b in slide["contact"]["bodies"].values()),
                                   work,places=13)
            self.assertAlmostEqual(sum(b["stored_J"] for b in slide["bodies"].values()),
                                   work,places=10)
