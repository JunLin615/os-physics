from copy import deepcopy
import json
import unittest

import numpy as np

from os_physics import follower_contact, project
from test_follower_envelope import crossed
from test_partition_skin import cut


def advance(job, state):
    skins = {name:follower_contact._skin(np.asarray(rows),**job["steps"][0][name])
             for name,rows in job["bodies"].items()}
    search = follower_contact._search(skins,job["pairs"],allow_friction=True)
    trial = {}
    out,_ = follower_contact._step(skins,search,{},split=True,friction=(state,.1,trial))
    return out,json.loads(json.dumps(dict(trial,time_s=state["time_s"]+.1)))


class Panels(unittest.TestCase):
    def test_switch(self):
        job = crossed()
        for pair,share in zip(job["pairs"],(.1,.6)):
            pair["friction"] = dict(mu=.5,kt_Pa_m=1000.,heat_to_source=share,wear_m3_J=.01)
        _,state = advance(job,dict(anchors=[],cumulative_slip_J=0.,time_s=0.))
        # Shift competition from x=.3 to .4. Slide parallel to the seam.
        step = job["steps"][0]
        for pt in step["pad"]["nodes_m"]:
            pt[1] += .01
        for pt in step["left"]["nodes_m"]:
            pt[2] += .002
        out,state = advance(job,state)
        changed = sum(s["area_m2"] for s in out["samples"] if s["transport"]=="new")
        self.assertAlmostEqual(changed,(.7**2-.6**2)/2)
        self.assertEqual(set(s["target"] for s in out["samples"] if s["transport"]=="new"),{"left"})
        by_target = {}
        for name,share in zip(("left","right"),(.1,.6)):
            value = sum(s["slip_work_J"] for s in out["samples"] if s["target"]==name)
            self.assertGreater(value,0.)
            self.assertAlmostEqual(out["bodies"][name]["friction_J"],(1-share)*value)
            by_target[name] = value
        self.assertAlmostEqual(out["bodies"]["pad"]["friction_J"],.1*by_target["left"]+.6*by_target["right"])
        np.testing.assert_allclose(out["residual"]["moment_Nm"],0,atol=1e-13)
        self.assertAlmostEqual(sum(r[1] for _,r in state["wear"]),sum(by_target.values())*.01)
        # Same placement should not add work.
        held,next_state = advance(job,state)
        self.assertAlmostEqual(held["slip_work_J"],0.)
        self.assertAlmostEqual(held["located_slip_J"],out["slip_work_J"])

    def test_cut(self):
        job = cut()
        for step in job["edits"][1:]:
            f = step["advance"]["follower"]
            f.update(split=True)
            f["pairs"][0]["competition"]="minimum_gap"
            f["pairs"][0]["friction"]["wear_m3_J"]=1e-6
        r = project.run(job,"partition_history")["history"][2]["interval"]["contact_steps"][0]
        report = r["skin_transfer"]["bar"]
        area = .25-.5*.005**2
        self.assertAlmostEqual(report["materials"]["A"]["carried_m2"],area)
        self.assertAlmostEqual(report["spring_after_J"],area*.002)
        self.assertAlmostEqual(report["wear"]["retained"]["wear_m3"],area*.0048*20e-6,15)
        self.assertAlmostEqual(r["contact"]["slip_work_J"],(.25-.5*.0051**2)*.0001*20)
        job["capacity_J_m3K"]["D"] = 72.
        for step in job["edits"][1:]:
            step["rebuilt"]["cell_regions"][-1] = "D"
            step["fill"] = deepcopy(step["fill"])
            step["fill"]["seat"]["D"] = step["fill"]["seat"].pop("C")
        from os_physics import partition_contact
        motion = step["advance"]
        motion["conductivity_W_mK"]["D"] = 3
        motion["material"]["D"] = motion["material"]["C"]
        f["expected"] = partition_contact.registration(step["rebuilt"],fixed=motion["fixed"],skins=f["skins"])
        r = project.run(job,"partition_history")["history"][2]["interval"]["contact_steps"][0]
        self.assertAlmostEqual(r["contact"]["slip_work_J"],0.)
        self.assertAlmostEqual(r["skin_transfer"]["bar"]["spring_after_J"],0.)
