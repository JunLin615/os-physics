import math
import unittest
from tempfile import TemporaryDirectory
from os_physics import examples, pulse_compare as pc, segment_store as store


class Clocks(unittest.TestCase):
    def test_linear(self):
        left = ((t,0,False,False) for t in (0,.3,2,3.2,5))
        right = ((t,t-2,False,False) for t in (-1,1,2.5,4))
        r = pc.integrate(left,right,limit=1)
        self.assertAlmostEqual(r["rms"],math.sqrt(4/3))
        self.assertEqual(r["compared_s"],4)
        self.assertAlmostEqual(r["above_s"],2)
        self.assertEqual(r["windows"],[dict(start_s=0,end_s=1,sign=-1),
                                       dict(start_s=3,end_s=4,sign=1)])

    def test_mask(self):
        left = [(t,None if t==2 else 0,t==4,t==3) for t in (0,1,2,3,4,5,8)]
        right = [(t,1,False,False) for t in range(9)]
        r = pc.integrate(left,right,limit=.5,max_gap_s=2,max_windows=1)
        self.assertEqual(r["compared_s"],2)
        self.assertEqual(r["excluded_s"],6)
        self.assertEqual(r["window_count"],2)
        self.assertEqual(len(r["windows"]),1)
        for reason in ("missing","projection","change","gaps"):
            self.assertEqual(r["left"][reason],1)
        self.assertIsNone(pc.integrate(left,[],limit=0)["rms"])
        with self.assertRaisesRegex(ValueError,"clock"):
            pc.integrate(left+left,[],limit=0)

    def test_archives(self):
        with TemporaryDirectory() as root:
            a,b,c = (root+"/"+x for x in "abc")
            job = examples.load("analysis/event_pulse")
            for path,analysis,dt in ((a,"event_stream",.04),(b,"event_pulse",.04),
                                     (c,"event_stream",.005)):
                store.create(path,dict(job,max_step_s=dt),analysis=analysis,source="test",revision="r")
                store.advance(path,revision="r")
            kw = dict(field="relative_m/1/0",unit="m",limit=.0001)
            self.assertEqual(pc.compare(a,b,**kw)["rms"],0)
            r = pc.compare(a,c,**kw)
            self.assertEqual(r["left"]["change"],2)
            self.assertGreater(r["rms"],0)
            self.assertIsNone(pc.compare(a,b,right_field="absent",**kw)["rms"])

    def test_end_hold(self):
        a = [(t,0,False,False) for t in (0,.5,1.5,2)]
        b = [(t,t,False,t==2) for t in range(3)]
        r = pc.integrate(a,b,limit=1,interpolation="end")
        self.assertAlmostEqual(r["rms"],math.sqrt(2.5))
        self.assertEqual(r["above_s"],1.)
        r = pc.integrate(a,b,limit=1,interpolation="end",exclude_changes=True)
        self.assertEqual(r["rms"],1.)
        self.assertEqual(r["compared_s"],1.)

    def test_travel(self):
        with TemporaryDirectory() as root:
            paths = [root+"/a",root+"/b"]
            job = examples.load("analysis/follower_slip")
            for body in job["bodies"].values():
                body["fixed_axes"] = {"z-":[0,1,2], "z+":[0,1,2]}
            job.update(track_motion=True,steps=[job["steps"][0],job["steps"][-1]])
            for path,n in zip(paths,(4,8)):
                job["steps"][-1].update(scans=n,event_s=.01)
                store.create(path,job,analysis="follower_solid",source="test",revision="r")
                store.advance(path,revision="r")
            kw = dict(field="contact/closed_m2",unit="m2",limit=0,interpolation="end")
            r = pc.compare(*paths,**kw)
            self.assertGreater(r["left"]["samples"],4)
            self.assertGreater(r["right"]["change"],0)
            self.assertEqual(r["compared_s"],1.)
            self.assertGreater(pc.compare(*paths,exclude_changes=True,**kw)["excluded_s"],0)
