from copy import deepcopy
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from os_physics import partition_contact, project, segment_store
from test_partition_spin import spin, turn


def history():
    job = spin()
    mesh = job["reference"]
    # Two disconnected seats leave a narrow gap across the source triangle.
    mesh["nodes_m"][5:] = [[.29,-1,-.01],[.29,3,-.01],[-3,-1,-.01],[0,0,-1],
                           [.31,-1,-.01],[4,-1,-.01],[.31,3,-.01],[.5,0,-1]]
    mesh["cell_regions"].append("C")
    mesh["cell_bodies"].append("right")
    mesh["tetrahedra"].append([9,11,10,12])
    mesh["faces"]["other"] = [[9,10,11]]
    job["fields"]["right"] = dict(C=dict(job["fields"]["seat"]["C"],nodes=[9,10,11,12]))
    step = job["edits"][1]
    step.update(retreat=["bar"],energy="follow")
    step.pop("rebuilt")
    step["fill"]["right"] = step["fill"]["seat"]
    a = step["advance"]
    f = a["follower"]
    f.update(split=True,start_m={})
    f["skins"]["right"] = "other"
    p, = f["pairs"]
    p.update(competition="minimum_gap")
    p["friction"].update(wear_m3_J=1e-3)
    f["pairs"].append(dict(p,target="right",friction=dict(p["friction"],heat_to_source=.7)))
    job["edits"] = job["edits"][:2]
    drive(step,mesh,0)
    return job


def drive(step,mesh,index):
    a = step["advance"]
    a["fixed"] = list(range(3*len(mesh["nodes_m"])))
    f = a["follower"]
    f["supports"] = {}
    for body,cell in zip(mesh["cell_bodies"],mesh["tetrahedra"]):
        dofs = f["supports"].setdefault(body,[])
        dofs.extend(i for n in cell for i in range(3*n,3*n+3) if i not in dofs)
    f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"])
    f["rotations"] = [dict.fromkeys(f["skins"],turn(.1*(k+1))) for k in (index,index+1)]
    f["translations_m"] = [dict(bar=(np.array(r["bar"]) @ [0,.005*k,-.011]).tolist())
                           for k,r in enumerate(f["rotations"],index)]


class Wear(unittest.TestCase):
    def test_history(self):
        job = history()
        first = project.run(job,"partition_history")["history"][1]
        mesh = first["retreat"]["rebuilt"]
        step = deepcopy(job["edits"][1])
        step["time_s"] = 2.
        f = step["advance"]["follower"]
        f.pop("start_m")
        f.pop("start_rotations")
        drive(step,mesh,2)
        job["edits"].append(step)
        rows = project.run(job,"partition_history")["history"]
        self.assertEqual(rows[1],first)
        for row in rows[1:]:
            cut = row["retreat"]["cuts"]["bar"]
            interval = row["interval"]
            steps = interval["contact_steps"]
            w = interval["structure"]["work"]
            self.assertAlmostEqual(sum(r["constraint_J"] for r in w["supports"].values()),
                                   w["constraint_J"],11)
            self.assertAlmostEqual(w["imbalance_J"],0.,10)
            self.assertAlmostEqual(sum(r["energy"]["kinetic"]["before_J"]
                for group in row["materials"].values() for r in group.values()),
                interval["structure"]["kinetic_J"],11)
            self.assertAlmostEqual(cut["removed_m3"],interval["contact_J"]*1e-3,14)
            if row["time_s"]==1.:
                self.assertAlmostEqual(steps[0]["contact"]["slip_work_J"],0.,11)
            else:
                self.assertAlmostEqual(steps[0]["skin_transfer"]["bar"]["spring_after_J"],0.,11)
                self.assertGreater(steps[0]["contact"]["slip_work_J"],0.)
                np.testing.assert_allclose(steps[0]["initial"]["current_m"],
                    np.asarray(mesh["nodes_m"])+steps[0]["initial"]["base_displacement_m"],atol=1e-14)
            pairs = steps[1]["contact"]["pairs"]["bar"]
            for name in ("seat","right"):
                self.assertGreater(pairs[name]["slip_J"],0.)
                self.assertAlmostEqual(pairs[name]["target_J"],
                    steps[1]["contact"]["bodies"][name]["friction_J"],12)
        # Integrate the uniform slip density over the two disjoint regions.
        p = rows[1]["interval"]["contact_steps"][1]["contact"]["pairs"]["bar"]
        self.assertAlmostEqual(p["seat"]["slip_J"],.5*(1-.71**2)*20*.0048,12)
        self.assertAlmostEqual(p["right"]["slip_J"],.5*.69**2*20*.0048,12)
        with TemporaryDirectory() as root:
            db = root+"/work.db"
            segment_store.create(db,job,analysis="partition_history",revision="a",source="synthetic")
            first = segment_store.advance(db,revision="a",budget=2)
            segment_store.advance(db,revision="a",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,2)["result"]["history"],rows[2:])

    def test_same_material_replacement(self):
        job = history()
        mesh = job["reference"]
        step = job["edits"][1]
        step.pop("retreat")
        step["rebuilt"] = mesh
        resume = deepcopy(step)
        resume["time_s"] = 2.
        f = resume["advance"]["follower"]
        f.pop("start_m")
        f.pop("start_rotations")
        drive(resume,mesh,2)
        job["edits"].append(resume)
        for piece,name in zip((step,resume),("original","replacement")):
            a = piece["advance"]
            f = a["follower"]
            f["identities"] = dict(right=[name],bar=["pad"])
            f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"],
                                                            identities=f["identities"])
        s = project.run(job,"partition_history")["history"][2]["interval"]["contact_steps"][0]
        report = s["skin_transfer"]["bar"]
        self.assertAlmostEqual(report["identities"]["pad"]["carried_m2"],.5*(1-.71**2),11)
        self.assertAlmostEqual(report["discarded_J"],.5*.69**2*.002,11)
        self.assertAlmostEqual(report["spring_after_J"],.5*(1-.71**2)*.002,11)
        f["identities"]["bar"][0] = "new pad"
        with self.assertRaisesRegex(ValueError,"registration"):
            project.run(job,"partition_history")
        f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"],
                                                        identities=f["identities"])
        s = project.run(job,"partition_history")["history"][2]["interval"]["contact_steps"][0]
        report = s["skin_transfer"]["bar"]
        self.assertAlmostEqual(report["spring_after_J"],0.,11)
        self.assertAlmostEqual(report["wear"]["retained"]["wear_m3"],0.,11)
