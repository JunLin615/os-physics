import unittest
from fractions import Fraction

from test_partition_contact import case
from test_partition_paths import crossing
from test_partition_windows import interval
from os_physics._partition_projection import _history


def traverse():
    job = case()
    a = job["edits"][1]["advance"]
    a["substeps"] = 1
    f = a["follower"]
    f["pairs"][0].update(competition="minimum_gap")
    f.update(start_m={"bar":[-1.,0.,-.011]}, translations_m=[{"bar":[1.,0.,-.011]}],
             projection_windows=True)
    return job


class Projection(unittest.TestCase):
    def test_pass(self):
        job = traverse()
        result = interval(job)
        self.assertEqual(result["contact_steps"][0]["contact"]["closed_m2"],0.)
        r = result["projection_windows"]
        # Widths at the three sample heights are 5/6, 5/6, 1/3.
        # The path is 2 m at 2 m/s. 100 Pa over 1/6 m² per site.
        self.assertAlmostEqual(r["normal_impulse_Ns"],100/6,delta=1e-10)
        self.assertFalse(r["unresolved"])
        for h in r["histories"]:
            self.assertEqual([s["state"] for s in h["spans"]],
                             ["unprojected","pressed","unprojected"])
            self.assertIsNone(h["events"][1]["before"]["gap_m"])
            self.assertAlmostEqual(h["events"][1]["after"]["gap_m"],-.001)

    def test_depth(self):
        job = traverse()
        f = job["edits"][1]["advance"]["follower"]
        f.update(start_m={"bar":[0,0,.09]}, translations_m=[{"bar":[0,0,-.11]}])
        r = interval(job)["projection_windows"]
        self.assertAlmostEqual(r["normal_impulse_Ns"],.5*1e5*.05*.25/2,10)
        for h in r["histories"]:
            self.assertEqual([s["state"] for s in h["spans"]],
                             ["unprojected","open","pressed","unprojected"])
            for e,t in zip(h["events"],[0,.25,.5,.75,1]):
                self.assertAlmostEqual(e["time_s"],t)

    def test_compete(self):
        job = crossing()
        f = job["edits"][1]["advance"]["follower"]
        del f["opening_time_s"],f["opening_scan"]
        f.update(projection_windows=True,split=False)
        f["translations_m"][-1]["other"][2] = .007
        r = interval(job)["projection_windows"]
        for h in r["histories"][-3:]:
            changes = [e for e in h["events"][1:-1] if e["before"]["partner"]!=e["after"]["partner"]]
            e, = changes
            self.assertEqual(e["before"]["partner"],["seat",0])
            self.assertEqual(e["after"]["partner"],["other",0])
            self.assertAlmostEqual(e["time_s"],(2+.3)/3)
            self.assertAlmostEqual(e["before"]["gap_m"],-.0001)

    def test_graze(self):
        job = traverse()
        a = job["edits"][1]["advance"]
        a["substeps"] = 2
        a["follower"].update(start_m={},translations_m=[{"bar":[0,0,-.01]},{}])
        r = interval(job)["projection_windows"]
        self.assertTrue(all(h["events"][-1]["grazing"] for h in r["histories"][:3]))
        self.assertEqual(r["normal_impulse_Ns"],0.)

    def test_unresolved(self):
        mid = Fraction(1,2)
        hits = {("seat",0):(mid,mid+Fraction(1,10**20),(Fraction(1),Fraction(0)))}
        spans,_ = _history(hits,0.,1.,1.,{})
        self.assertTrue(spans[1]["unresolved"])
        self.assertGreater(spans[1]["duration_s"],0.)

    def test_two_pads(self):
        job = crossing()
        a = job["edits"][1]["advance"]
        a["substeps"] = 1
        f = a["follower"]
        del f["opening_time_s"], f["opening_scan"]
        f.update(start_m={"bar":[-1.,0.,-.014],"other":[2.,0.,0.]},
                 translations_m=[{"bar":[4.,0.,-.014],"other":[2.,0.,0.]}],
                 projection_windows=True,split=False)
        r = interval(job)["projection_windows"]
        for h in r["histories"]:
            self.assertEqual([s["partner"] for s in h["spans"]],
                             [None,["seat",0],None,["other",0],None])
            first,second = h["spans"][1::2]
            self.assertAlmostEqual(second["interval_s"][0]-first["interval_s"][0],.4)
            self.assertAlmostEqual(first["normal_impulse_Ns"],4*second["normal_impulse_Ns"])
