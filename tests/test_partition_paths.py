from copy import deepcopy
import unittest
import numpy as np

from os_physics import partition_contact,partition_response,project
from test_partition_contact import case


def crossing(dx=0.):
    job = case()
    mesh = job["reference"]
    mesh["nodes_m"] += [[0,0,-.013],[1.1,0,-.013],[0,1.1,-.013],[0,0,-1.003]]
    mesh["nodes_m"][6][0] = mesh["nodes_m"][7][1] = 1.1
    mesh["tetrahedra"].append([9,11,10,12])
    mesh["faces"]["other"] = [[9,10,11]]
    mesh["cell_bodies"].append("other")
    mesh["cell_regions"].append("C")
    job["fields"]["other"] = deepcopy(job["fields"]["seat"])
    job["fields"]["other"]["C"]["nodes"] = list(range(9,13))
    for e in job["edits"]:
        e["fill"]["other"] = e["fill"]["seat"]
    a = job["edits"][1]["advance"]
    a.update(substeps=3,fixed=list(range(39)))
    f = a["follower"]
    f["skins"]["other"] = "other"
    f["expected"] = partition_contact.registration(mesh,fixed=a["fixed"],skins=f["skins"])
    f["pairs"][0]["competition"] = "minimum_gap"
    f["pairs"][0]["friction"]["wear_m3_J"] = .001
    f["pairs"].append(dict(f["pairs"][0],target="other"))
    f.update(split=True,release_heat=True,opening_time_s=1e-11,opening_scan=2)
    f["translations_m"][1]["bar"][0] += dx
    f["translations_m"].append(dict(bar=[.005+dx,0,-.011],seat=[0,0,-.003],other=[0,0,.003]))
    return job


class Paths(unittest.TestCase):
    def test_short_opening(self):
        r = project.run(crossing(),"partition_history")["history"][1]["interval"]
        steps = r["contact_steps"]
        self.assertEqual(len(steps),7)
        event,opened,reclosed = steps[-3:]
        self.assertAlmostEqual(event["elapsed_s"],7/9,10)
        self.assertEqual(event["opening_root"]["sites"],[["bar",0]])
        self.assertAlmostEqual(event["contact"]["released_J"],.001,11)
        self.assertAlmostEqual(opened["contact"]["closed_m2"],0.)
        self.assertAlmostEqual(reclosed["contact"]["bodies"]["other"]["force_N"][2],-50.)
        self.assertAlmostEqual(r["imbalance_J"],0.,10)

    def test_full_path(self):
        h = 1e-6
        obj = partition_response.solve(nominal=crossing(),plus=crossing(h),minus=crossing(-h),
                                       step=h,method="paths")
        rows = obj["steps"]
        impulse = np.asarray(rows[3]["nominal"]["interval_reaction_impulse_Ns"])
        self.assertAlmostEqual(impulse[:5,2].sum(),-50.*2/3,10)
        self.assertAlmostEqual(rows[3]["nominal"]["active_spring_J"],.001,11)
        self.assertAlmostEqual(rows[4]["nominal"]["released_J"],.001,11)
        self.assertAlmostEqual(rows[-1]["nominal"]["slip_J"],.048,11)
        for side in ("forward","backward","central"):
            self.assertAlmostEqual(rows[-1][side]["wear_m3"],.01,10)
            self.assertAlmostEqual(rows[-1][side]["slip_J"],10.,8)
            self.assertAlmostEqual(rows[-1][side]["located_wear_m3"],.01,10)

    def test_event_motion(self):
        def perturbed(delta):
            j = crossing()
            f = j["edits"][1]["advance"]["follower"]
            f["translations_m"][-1]["seat"][2] -= delta
            return j
        h = 1e-7
        rows = partition_response.solve(nominal=perturbed(0.),plus=perturbed(h),
            minus=perturbed(-h),step=h,method="paths")["steps"]
        root = rows[4]
        self.assertAlmostEqual(root["central"]["time_s"],-.001/(3*.003**2),4)
        for item in root["opening_roots"]:
            self.assertLessEqual(item["bracket_s"][1]-item["bracket_s"][0],1e-11)

    def test_reclosure(self):
        def shifted(delta):
            j = crossing()
            f = j["edits"][1]["advance"]["follower"]
            f["resolve_closing"] = True
            f["translations_m"][-1]["other"][2] += delta
            return j
        interval = project.run(shifted(0.),"partition_history")["history"][1]["interval"]
        root,final = interval["contact_steps"][-2:]
        self.assertAlmostEqual(root["elapsed_s"],8/9,10)
        self.assertEqual(root["closing_root"]["sites"],[["bar",0]])
        for s in root["contact"]["samples"]:
            self.assertTrue(s["insulate_until_closed"])
            self.assertEqual(s["heat_W"],0.)
        self.assertGreater(final["contact"]["bodies"]["other"]["heat_W"],0.)
        self.assertAlmostEqual(interval["imbalance_J"],0.,10)
        h = 1e-7
        r = partition_response.solve(nominal=shifted(0.),plus=shifted(h),minus=shifted(-h),
                                     step=h,method="paths")["steps"][-2]
        self.assertAlmostEqual(r["central"]["time_s"],-.002/(3*.003**2),4)

    def test_fixed_closure(self):
        j = case()
        f = j["edits"][1]["advance"]["follower"]
        f.update(release_heat=True,opening_time_s=1e-10,resolve_closing=True,
                 start_m=dict(bar=[0.,0.,0.]))
        interval = project.run(j,"partition_history")["history"][1]["interval"]
        first = interval["contact_steps"][0]
        self.assertAlmostEqual(first["elapsed_s"],.5*.01/.011,9)
        self.assertEqual(len(first["closing_root"]["sites"]),3)
        self.assertEqual(first["contact"]["bodies"]["seat"]["heat_W"],0.)
