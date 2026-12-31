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
