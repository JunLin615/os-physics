from math import acos, cos, pi, sin, sqrt
import unittest

from os_physics import partition_contact
from test_partition_paths import crossing
from test_partition_projection_steps import sweep
from test_partition_spin import turn
from test_partition_windows import interval


def pivot():
    job = sweep()
    f = job["edits"][1]["advance"]["follower"]
    f.update(start_m={"bar":[0,0,-.011]},translations_m=[{"bar":[0,0,-.011]}],
             start_rotations={"bar":turn(-1.4)},rotations=[{"bar":turn(1.4)}])
    return job


def rock():
    job = pivot()
    a = job["edits"][1]["advance"]
    f = a["follower"]
    def tilt(x):
        return [[cos(x),0,sin(x)],[0,1,0],[-sin(x),0,cos(x)]]
    f.update(start_m={"bar":[0,0,-.01]},translations_m=[{"bar":[0,0,-.01]}],
             start_rotations={"bar":tilt(-.06)},rotations=[{"bar":tilt(.06)}],
             load_changes=[dict(time_s=.7,cell_power_W=[0.,0.,1.])])
    f["expected"] = partition_contact.registration(job["reference"],fixed=a["fixed"],
        skins=f["skins"],load_changes=f["load_changes"])
    return job


class Arc(unittest.TestCase):
    def check_impulse(self,result,expected):
        report = result["projection_windows"]
        self.assertFalse(report["unresolved"])
        self.assertAlmostEqual(report["normal_impulse_Ns"],expected,delta=2e-10)
        total = sum(s["contact"]["normal_impulse_Ns"] for s in result["contact_steps"])
        self.assertAlmostEqual(total,expected,delta=2e-10)
        self.assertAlmostEqual(result["imbalance_J"],0.,9)

    def test_hidden_quadrant(self):
        result = interval(pivot())
        # Each site sweeps a quadrant within x+y<1 over a 2.8 rad turn.
        self.check_impulse(result,.5*100*pi/2/2.8)
        self.assertGreater(result["contact_J"],0.)
        for h in result["projection_windows"]["histories"]:
            self.assertEqual([s["state"] for s in h["spans"]],
                             ["unprojected","pressed","unprojected"])
        job = pivot()
        del job["edits"][1]["advance"]["follower"]["projection_step_s"]
        self.assertEqual(interval(job)["contact_J"],0.)

    def test_edge_excursion(self):
        job = pivot()
        f = job["edits"][1]["advance"]["follower"]
        f.update(start_m={"bar":[.015,.015,-.011]},translations_m=[{"bar":[.015,.015,-.011]}],
                 start_rotations={"bar":turn(.3)},rotations=[{"bar":turn(.78)}])
        # One orbit peaks just beyond the diagonal edge, while meeting
        # the edge inequality at both ends of the motion interval.
        r = interval(job)
        excursion, = [h for h in r["projection_windows"]["histories"]
                      if [s["state"] for s in h["spans"]]==["pressed","unprojected","pressed"]]
        width = 2*acos((.97+1e-12)*6/sqrt(34))/.48
        self.assertAlmostEqual(excursion["spans"][1]["duration_s"],width,11)

    def test_integral(self):
        result = interval(rock())
        # Contact on positive angles only, depth x sin(theta), integral x dA=1/6.
        self.check_impulse(result,1e5*(1-cos(.06))/(6*.12))
        self.assertAlmostEqual(result["input_J"],.3)
        self.assertEqual(result["substeps"],3)
        for h in result["projection_windows"]["histories"]:
            self.assertAlmostEqual(h["events"][1]["time_s"],.5)
            self.assertEqual(h["events"][1]["at"]["state"],"touching")

    def test_reverse_from_disk(self):
        from copy import deepcopy
        from tempfile import TemporaryDirectory
        from os_physics import project, segment_store
        job = rock()
        step = job["edits"][1]
        step["advance"]["follower"]["carry"] = True
        back = deepcopy(step)
        back["time_s"] = 2.
        f = back["advance"]["follower"]
        del f["start_m"]
        f["rotations"] = [f.pop("start_rotations")]
        job["edits"].append(back)
        result = project.run(job,"partition_history")["history"][2]
        self.check_impulse(result["interval"],1e5*(1-cos(.06))/(6*.12))
        with TemporaryDirectory() as root:
            db = root+"/turn.db"
            segment_store.create(db,job,analysis="partition_history",revision="a",source="synthetic")
            first = segment_store.advance(db,revision="a",budget=2)
            segment_store.advance(db,revision="a",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,2)["result"]["history"],[result])

    def test_compete(self):
        job = crossing()
        a = job["edits"][1]["advance"]
        a["substeps"] = 1
        f = a["follower"]
        del f["opening_scan"],f["opening_time_s"]
        f.update(start_m={"bar":[0,0,-.014]},translations_m=[{"bar":[0,0,-.014],"other":[0,0,.006]}],
                 start_rotations={},rotations=[{"bar":turn(.1)}],split=False,
                 projection_windows=True,projection_step_s=1e-12)
        result = interval(job)
        self.check_impulse(result,.5*(400+550)/2)
        for h in result["projection_windows"]["histories"]:
            self.assertEqual([s["partner"][0] for s in h["spans"]],["seat","other"])
            self.assertAlmostEqual(h["events"][1]["time_s"],.5)

    def test_fixed_receiver_frame(self):
        import numpy as np
        job = pivot()
        f = job["edits"][1]["advance"]["follower"]
        # Common fixed tilt of both bodies plus a common linear drift.
        rotation = np.array([[1,0,0],[0,0,-1],[0,1,0]])
        for pose in [f["start_rotations"],f["rotations"][0]]:
            pose.update(bar=(rotation @ pose["bar"]).tolist(),seat=rotation.tolist())
        f.update(start_m={"bar":[0,.011,0]},
                 translations_m=[{"bar":[.03,.011,.01],"seat":[.03,0,.01]}])
        self.check_impulse(interval(job),.5*100*pi/2/2.8)

    def test_scope(self):
        job = pivot()
        f = job["edits"][1]["advance"]["follower"]
        f["rotations"][0]["seat"] = turn(.01)
        with self.assertRaisesRegex(ValueError,"receiver orientation"):
            interval(job)
        f["rotations"][0] = {"bar":turn(pi-1.4)}
        with self.assertRaisesRegex(ValueError,"half-turn"):
            interval(job)
