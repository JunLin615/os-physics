import unittest
import numpy as np
from os_physics import _partition_skin,project
from test_follower_envelope import crossed
from test_partition_panels import advance
from test_partition_skin import cut


def snapshot(job,state):
    patches = {}
    for name,rows in job["bodies"].items():
        points = np.asarray(job["steps"][0][name]["nodes_m"])[rows].tolist()
        patches[name] = dict(reference_m=points,current_m=points,material=["A"])
    return dict(patches=patches,pairs=job["pairs"],state=state)


class Routes(unittest.TestCase):
    def test_switch(self):
        job = crossed()
        for p in job["pairs"]:
            p["friction"] = dict(mu=.5,kt_Pa_m=1000.,heat_to_source=.4,wear_m3_J=.01)
        _,state = advance(job,dict(anchors=[],heat=[],cumulative_slip_J=0.,time_s=0.))
        for point in job["steps"][0]["pad"]["nodes_m"]:
            point[1] += .01
        _,state = advance(job,state)
        old = snapshot(job,state)
        for point in job["steps"][0]["left"]["nodes_m"]:
            point[2] += .002
        new = snapshot(job,None)
        _,reports = _partition_skin.carry(old,new)
        report = reports["pad"]
        routes = report["routes"]
        changed = [r for r in routes if r["old"][1]=="right" and r["new"][1]=="left"]
        self.assertAlmostEqual(sum(r["reference_m2"] for r in changed),(.7**2-.6**2)/2,12)
        self.assertAlmostEqual(sum(r["carried_spring_J"] for r in changed),0.)
        self.assertGreater(sum(r["discarded_spring_J"] for r in changed),0.)
        self.assertGreater(sum(r["wear_m3"] for r in changed),0.)
        self.assertAlmostEqual(sum(r["source_J"]+r["target_J"] for r in routes),
                               report["wear"]["before"]["slip_J"],12)
        self.assertAlmostEqual(sum(r["discarded_spring_J"] for r in routes),
                               report["discarded_J"],12)

    def test_removed(self):
        result = project.run(cut(),"partition_history")["history"][2]
        routes = result["interval"]["contact_steps"][0]["skin_transfer"]["bar"]["routes"]
        lost = [r for r in routes if r["new"][0] is None]
        self.assertAlmostEqual(sum(r["reference_m2"] for r in lost),.25)
        self.assertAlmostEqual(sum(r["discarded_spring_J"] for r in lost),.0005)
        self.assertAlmostEqual(sum(r["target_J"] for r in lost),.7*.024)
        self.assertAlmostEqual(sum(r["slip_J"] for r in lost),.024)
