from copy import deepcopy
import unittest

from os_physics import partition_contact, partition_edit, project
from test_partition_edit import job
from test_partition_memory import memory
from test_partition_wear import drive, history


def resume(j, mesh, axes):
    step = deepcopy(j["edits"][1])
    step["time_s"] = 2.
    a = step["advance"]
    f = a["follower"]
    f.pop("start_m")
    f.pop("start_rotations")
    drive(step, mesh, 2)
    f["history_axes"] = axes
    f["expected"] = partition_contact.registration(mesh, fixed=a["fixed"], skins=f["skins"],
                                                    history_axes=axes)
    j["edits"].append(step)
    return project.run(j,"partition_history")["history"][2]["interval"]["contact_steps"][0]


class MaterialColumns(unittest.TestCase):
    def test_retreat(self):
        j = history()
        f = j["edits"][1]["advance"]["follower"]
        f["split"] = False
        for p in f["pairs"]:
            p.pop("competition")
            p["area_fraction"] = .5
        first = project.run(j,"partition_history")["history"][1]
        cut = first["retreat"]
        record = resume(j, cut["rebuilt"], {"bar":[0,0,-1]})
        report = record["skin_transfer"]["bar"]
        self.assertGreater(report["spring_after_J"],0.)
        self.assertAlmostEqual(report["chart"]["parent_faces"][0]["0"],
                               report["chart"]["after_m2"][0])
        self.assertEqual(report["chart"]["parent_faces"][1:],[{},{}])  # new B
        # Two 1/2 lanes, two sites on one partner and one on the other.
        self.assertAlmostEqual(report["heat"]["before"]["source_J"],.024*(2*.3+.7)/3)
        for stage in ("before","retained","removed"):
            heat = sum(report["heat"][stage].values())
            self.assertAlmostEqual(heat,report["wear"][stage]["slip_J"])
            self.assertAlmostEqual(heat*1e-3,report["wear"][stage]["wear_m3"])
        self.assertGreater(report["wear"]["removed"]["wear_m3"],0.)
        self.assertGreater(report["wear"]["retained"]["wear_m3"],0.)

    def test_split_replacement(self):
        j = history()
        mesh = j["reference"]
        step = j["edits"][1]
        step.pop("retreat")
        step.update(rebuilt=mesh,replace=[["bar","A"]])
        j["points"] = dict(probe=dict(body="bar",material="A",point_m=[0,0,.1]))
        step["advance"]["follower"]["identities"] = dict(bar=["pad"])
        f = step["advance"]["follower"]
        f["expected"] = partition_contact.registration(mesh,fixed=step["advance"]["fixed"],
                                                        skins=f["skins"],identities=f["identities"])
        step2 = deepcopy(step)
        step2.pop("replace")
        step2["time_s"] = 2.
        g = step2["advance"]["follower"]
        g.pop("start_m")
        g.pop("start_rotations")
        drive(step2,mesh,2)
        g["expected"] = f["expected"]
        j["edits"].append(step2)
        r = project.run(j,"partition_history")
        event = r["lineage"]["probe"]["events"][1]
        self.assertEqual((event["before_id"],event["after_id"],event["jump"]),(1,2,None))
        t = r["history"][2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertEqual(t["spring_after_J"],0.)
        self.assertEqual(sum(t["heat"]["retained"].values()),0.)
        self.assertGreater(sum(t["heat"]["removed"].values()),0.)
        self.assertEqual(t["wear"]["retained"]["wear_m3"],0.)

    def test_replacement(self):
        j = job()
        memory(j)
        j.update(rebuilt=j["reference"],replace=[["bar","B"]],
                 energy=dict(material={m:dict(E_Pa=1e7,nu=.25,rho_kg_m3=1200) for m in "AB"}))
        r = partition_edit.solve(**j)
        self.assertEqual(r["lineage"]["c"]["status"],"replaced")
        self.assertEqual(r["fields"]["bar"]["B"]["temperature_K"],[301]*4)
        self.assertAlmostEqual(r["totals"]["removed_J"],24.)
        self.assertAlmostEqual(r["totals"]["added_J"],4.)
        k = r["materials"]["bar"]["B"]["energy"]["kinetic"]
        self.assertAlmostEqual(k["removed_J"],.5*1200*.01**2/12)
        self.assertAlmostEqual(k["retained_J"],0.)
        self.assertAlmostEqual(k["projection_loss_J"],0.)
