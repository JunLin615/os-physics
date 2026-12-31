from copy import deepcopy
import json
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import cad_shared, follower_solid, follower_remesh, segment_store
from test_follower_remesh import example
from test_cad_reshape import tetra


def setup():
    job, steps, _ = example()
    for pair in job["pairs"]:
        pair["friction"]["wear_m3_J"] = 1e-9
    names = job["bodies"]
    edit = dict(bodies=deepcopy(names), pairs=deepcopy(job["pairs"]),
                old_material=dict.fromkeys(names,"Al"), new_material=dict.fromkeys(names,"Al"),
                added_K=dict.fromkeys(names,302.), added_displacement_m=dict.fromkeys(names,[0.]*3),
                reference_K=300.)
    return job, steps, deepcopy(job["geometry"]), edit


class Edit(unittest.TestCase):
    def test_half(self):
        job, steps, rebuilt, edit = setup()
        rebuilt["bodies"]["shoe"]["mesh"]["placement"] = dict(
            axes=np.eye(3).tolist(), origin_m=[.005,0,0], local_frame="block")
        r = follower_remesh.solve(**job, before=steps[:2], after=[steps[1]],
                                  mixed=True, rebuilt=rebuilt, edit=edit)
        json.dumps(r,allow_nan=False)
        row = r["mapping"]["transfer"]["shoe"]
        for key in ("removed_m3","retained_m3","added_m3"):
            self.assertAlmostEqual(row[key],.5e-6,places=16)
        self.assertAlmostEqual(row["added_J"],1.)
        self.assertAlmostEqual(row["imbalance_J"],0.)
        shoe = r["mapping"]["traction"]["shoe"]
        for key in ("removed","retained"):
            self.assertAlmostEqual(shoe["wear"][key]["slip_J"],12e-6,places=13)
            self.assertAlmostEqual(shoe["wear"][key]["wear_m3"],12e-15,places=22)
        self.assertAlmostEqual(sum(s["overlap_m2"] for s in shoe["sites"]),5e-5,places=14)
        for ledger in (shoe,shoe["combined"]):
            for key in ("force_N","moment_Nm"):
                np.testing.assert_allclose(np.add(ledger["retained"][key],ledger["lost"][key]),
                                           ledger["before"][key],atol=1e-13)
        self.assertAlmostEqual(shoe["retained"]["force_N"][0],-3.)
        self.assertAlmostEqual(shoe["retained"]["moment_Nm"][2],.015)
        self.assertAlmostEqual(r["after"]["restart"]["cumulative_slip_J"],24e-6,places=13)
        self.assertAlmostEqual(shoe["spring_before_J"],18e-6,places=13)
        self.assertAlmostEqual(shoe["spring_after_J"],18e-6-shoe["discarded_J"]
                               + shoe["projection_change_J"],places=13)

    @unittest.expectedFailure  # #2682, uniform shear on the retained half
    def test_retained_force(self):
        job, steps, rebuilt, edit = setup()
        rebuilt["bodies"]["shoe"]["mesh"]["placement"] = dict(
            axes=np.eye(3).tolist(), origin_m=[.005,0,0], local_frame="block")
        r = follower_remesh.solve(**job,before=steps[:2],after=[steps[1]],
                                  mixed=True,rebuilt=rebuilt,edit=edit)
        self.assertAlmostEqual(r["mapping"]["traction"]["shoe"]["after"]["force_N"][0],-3.)

    def test_replace(self):
        for name in ("left","shoe"):
            job,steps,rebuilt,edit = setup()
            edit["new_material"][name] = "Cu"
            edit["bodies"][name]["capacity_J_m3K"] *= 2
            r = follower_remesh.solve(**job, before=steps[:2], after=[steps[1]],
                                      mixed=True, rebuilt=rebuilt, edit=edit)
            row = r["mapping"]["transfer"][name]
            self.assertEqual(row["retained_J"],0.)
            self.assertAlmostEqual(row["added_J"],4.)
            report = r["mapping"]["traction"]["shoe"]
            self.assertAlmostEqual(report["lost"]["force_N"][0],-6.)
            self.assertAlmostEqual(report["lost"]["moment_Nm"][2],.03)
            self.assertAlmostEqual(report["discarded_J"],18e-6,places=13)
            self.assertEqual(report["spring_after_J"],0.)
            self.assertAlmostEqual(report["wear"]["retained"]["slip_J"],
                                   0. if name=="shoe" else 24e-6,places=13)
            self.assertAlmostEqual(r["after"]["history"][0]["contact"]["slip_work_J"],0.)
            edit["new_material"][name] = "Al"
            with self.assertRaisesRegex(ValueError,"material ID"):
                follower_remesh.remesh(**job, restart=r["before"]["restart"],
                                       mixed=True, rebuilt=rebuilt, edit=edit)

    def test_new_body(self):
        job,steps,rebuilt,edit = setup()
        for table in (rebuilt["bodies"],edit["bodies"],edit["new_material"],
                      edit["added_K"],edit["added_displacement_m"]):
            table["new"] = table.pop("shoe")
        for pair in edit["pairs"]:
            pair["source"] = "new"
        edit["added_poses"] = dict(new=steps[1]["loads"]["shoe"])
        r = follower_remesh.solve(**job,before=steps[:2],after=[dict(dt_s=1.,loads=edit["added_poses"])],
                                  mixed=True, rebuilt=rebuilt, edit=edit)
        old, new = [r["mapping"]["traction"][k] for k in ("shoe","new")]
        self.assertAlmostEqual(old["wear"]["removed"]["slip_J"],24e-6,places=13)
        self.assertAlmostEqual(new["fresh_pressed_reference_m2"],1e-4,places=14)
        self.assertEqual(r["after"]["restart"]["time_s"],3.)

    def test_decay(self):
        job,steps,rebuilt,edit = setup()
        r = follower_remesh.solve(**job,before=steps[:3],after=steps[3:4],
                                  mixed=True, rebuilt=rebuilt, edit=edit)
        shoe = r["mapping"]["traction"]["shoe"]
        self.assertAlmostEqual(shoe["relaxation_J"],18e-6*(1-np.exp(-1)),places=13)
        self.assertAlmostEqual(r["after"]["history"][0]["contact"]["bodies"]["shoe"]["force_N"][0],
                               -6/np.e)

    def test_affine(self):
        u = np.array(tetra()["nodes_m"])*1e-4
        result = cad_shared.reshape(tetra(),tetra(),temperature_K=[301]*4,capacity_J_m3K=dict(Al=10),
            reference_K=300, added_K={"part":302}, displacement_m=u,added_displacement_m={"part":[0]*3})
        np.testing.assert_allclose(result["displacement_m"],u,atol=1e-16)

    def test_archive(self):
        job,steps,rebuilt,edit = setup()
        with TemporaryDirectory() as root:
            path = root+"/shoe.db"
            job.update(steps=[steps[0],dict(steps[-1],scans=3,event_s=.02)])
            segment_store.create(path,job,analysis="follower_stream",source="synthetic",revision="test")
            segment_store.advance(path,revision="test",budget=2)
            r = follower_remesh.from_archive(path,1,rebuilt=rebuilt,edit=edit)
            state = segment_store.sample(path,1)["result"]["restart"]
            self.assertIsNotNone(r["archive"]["command"]["cursor"])
            self.assertEqual(r["job"]["restart"]["time_s"],state["time_s"])
            end = follower_solid.solve(**r["job"],steps=[dict(dt_s=1.,loads=state["poses"])])
            self.assertAlmostEqual(end["restart"]["cumulative_slip_J"],state["cumulative_slip_J"])
