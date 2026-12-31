import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from os_physics import examples, history_compare as hc, thermal, segment_store


class Histories(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def sensor(self, name, rows, unit="m", frame="bench", kind="point", **options):
        path = self.root/(name+".jsonl")
        label = dict(unit=unit,site="tip",kind=kind)
        header = dict(source="synthetic",frame=frame,revision="demo",fields=dict(y=label))
        with path.open("w") as f:
            print(json.dumps(header),file=f)
            for t,y,ok in rows:
                print(json.dumps(dict(time_s=t,y=y,ok=ok)),file=f)
        return dict(path=path,field="y",mask="ok",**label,**options)

    def test_vectors(self):
        a = self.sensor("a",[(t,[0,0],True) for t in range(6)])
        b = self.sensor("b",[(t,[3*t,4*t],t!=3) for t in (0,.25,2,3,4,5)])
        r = hc.compare(a,b,gates=[[[1,2],[0,2]],[[1,2],[1,4]]])
        self.assertEqual(r["compared_s"],3)
        self.assertAlmostEqual(r["rms"],5*math.sqrt((8+125-64)/9))
        self.assertEqual(r["gates"][0]["difference"],[3,4])
        self.assertIsNone(r["gates"][1]["difference"])
        self.assertEqual(r["gates"][1]["right"]["covered_s"],1)
        self.assertEqual(hc.compare(a,dict(b,max_gap_s=1))["compared_s"],1.25)
        self.assertEqual(hc.compare(a,dict(b,offset_s=5))["compared_s"],0)
        with self.assertRaises(ValueError):
            hc.compare(a,dict(b,site="other"))

    def test_conservative(self):
        a = dict(path=self.root/"heat",field="interval/input_J",site="tip",unit="J",kind="interval")
        kw = dict(source="test",revision="demo",frame="local")
        job = examples.load("thermal-switches")
        thermal.stream(a["path"],job,budget=1,**kw)
        b = self.sensor("b",[(t,v,True) for t,v in [(0,7),(1,7),(1.25,32),(2,107),(6,107)]],
                        unit="J",frame="local",kind="cumulative")
        gates = [[g,g] for g in ([0,1.375],[1.375,6])]
        self.assertIsNone(hc.compare(a,b,gates=gates)["gates"][0]["difference"])
        thermal.stream(a["path"],job,resume=True,**kw)
        r = hc.compare(a,b,gates=gates)
        self.assertEqual(r["rms"],0.)
        self.assertEqual(r["left_integral"],[100.])
        self.assertEqual([g["right"]["value"] for g in r["gates"]],[[37.5],[62.5]])
        self.assertEqual(r["compared_s"],6)
        x = dict(a,field="temperature_K/0",unit="K",kind="point")
        self.assertEqual(hc.compare(x,x)["peak"]["norm"],0.)
        with self.assertRaisesRegex(ValueError,"unit"):
            hc.compare(x,dict(x,unit="C"))

    def test_p1(self):
        path = self.root/"pulse.db"
        job = examples.load("analysis/solid_pulse")
        segment_store.create(path,job,analysis="solid_pulse",source="test",revision="demo")
        segment_store.advance(path,revision="demo")
        a = dict(path=path,field="temperature_K",point_m=[.25]*3,location="nodes",unit="K",site="tip")
        rows = [segment_store.sample(path,i)["result"]["steps"][0] for i in range(3)]
        b = self.sensor("b",[(r["time_s"],sum(r["temperature_K"][:4])/4,True) for r in rows],unit="K")
        self.assertAlmostEqual(hc.compare(a,b)["rms"],0)
        s = dict(a,field="stress_Pa",location="cells",unit="Pa")
        self.assertEqual(hc.compare(s,s)["left"]["components"],6)
        with self.assertRaisesRegex(ValueError,"uncovered"):
            hc.compare(dict(a,point_m=[5,0,0]),a)
        e = dict(path=path,field="input_J",unit="J",site="tip",kind="interval")
        self.assertEqual(hc.compare(e,e)["left_integral"],[sum(r["input_J"] for r in rows)])

    def resumed(self, job):
        token = None
        for _ in range(100):
            report = hc.compare(**job,budget=1,checkpoint=token)
            if report["complete"]:
                self.assertEqual(report,hc.compare(**job))
                return report
            token = json.loads(json.dumps(report["checkpoint"]))
        self.fail("cursor stalled")

    def test_resets(self):
        a = self.sensor("a",[(0,9,True),(1,11,True),(2,3,True),(3,8,True)],"J",kind="cumulative")
        lines = a["path"].read_text().splitlines()
        for i in range(1,len(lines)):
            lines[i] = json.dumps(dict(json.loads(lines[i]),baseline=1 if i==3 else None,phase=i!=4))
        a["path"].write_text("\n".join(lines))
        a.update(reset="baseline",mask=["ok","phase"])
        b = self.sensor("b",[(i/2,1,True) for i in range(10)],"J",kind="interval")
        job = dict(left=a,right=b,gates=[[[0,2],[1,3]]])
        report = self.resumed(job)
        self.assertEqual(report["left_integral"],[4])
        self.assertEqual(report["left"]["resets"],1)
        self.assertEqual(report["rms"],0)
        self.assertEqual(report["gates"][0]["difference"],[0])
        jobs = dict(first=job,second=dict(left=b,right=b))
        token = hc.batch(jobs,budget=2)["checkpoint"]
        with self.assertRaises(ValueError):
            hc.batch(dict(reversed(list(jobs.items()))),budget=2,checkpoint=token)
        r = hc.batch(jobs,budget=100,checkpoint=token)
        self.assertEqual(r["reports"]["first"],report)

    def test_quadratic(self):
        from itertools import combinations
        from os_physics.field_store import Journal
        case = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],tetrahedra=[[0,1,2,3]])
        path = self.root/"quadratic"
        writer = Journal(path,dict(u=dict(path="u",unit="m",dtype="float64")),
                         frame="bench",revision="test",source="polynomial",case=case)
        pairs = list(combinations([3,2,1,0],2))
        for t in range(4):
            writer.append(dict(time_s=t,u=[0,t,0,0],mid_edges=pairs,
                               mid_u=[t/4 if 1 in p else 0 for p in pairs]))
        a = dict(path=path,field="u",unit="m",site="tip",point_m=[.25]*3,location="p2")
        b = self.sensor("b",[(i,i/16,True) for i in range(5)])
        self.assertEqual(self.resumed(dict(left=a,right=b))["rms"],0.)
        token = hc.compare(a,b,budget=1)["checkpoint"]
        b["path"].touch()
        with self.assertRaisesRegex(ValueError,"changed"):
            hc.compare(a,b,checkpoint=token)

    def test_body(self):
        path = self.root/"shoe.db"
        job = examples.load("analysis/follower_slip")
        segment_store.create(path,job,analysis="follower_solid",source="test",revision="demo")
        segment_store.advance(path,revision="demo")
        a = dict(parts=[dict(path=path),dict(path=path,offset_s=10)],body="left",
                 field="temperature_K",unit="K",site="tip",point_m=[.002,.003,.004],location="nodes")
        r = self.resumed(dict(left=a,right=a,gates=[[[0,11],[0,11]]]))
        self.assertEqual(r["rms"],0.)
        self.assertIsNone(r["gates"][0]["difference"])
        self.assertEqual(len(r["left"]["parts"]),2)
        with self.assertRaisesRegex(ValueError,"overlapping"):
            hc.compare(dict(a,parts=[dict(path=path)]*2),a)

    def test_contact_stream(self):
        from os_physics import field_store
        from test_quadratic_contact import QuadraticContact
        fixture = QuadraticContact()
        fixture.setUp()
        job = fixture.job
        job["thermal"]["times_s"] = [0,1,2]
        job["steps"] *= 2
        path = self.root/"contact"
        field_store.stream(path,job,source="synthetic",revision="demo")
        a = dict(path=path,field="temperature_K",unit="K",site="tip",
                 point_m=[.25]*3,location="p2")
        self.assertEqual(self.resumed(dict(left=a,right=a))["compared_s"],1)
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            hc.compare(dict(a,point_m=[.25,.25,0]),a)

    def test_branch(self):
        from test_follower_edit import setup
        from os_physics import follower_remesh
        job,steps,rebuilt,edit = setup()
        rebuilt["bodies"]["shoe"]["mesh"]["placement"] = dict(
            axes=[[1,0,0],[0,1,0],[0,0,1]],origin_m=[.005,0,0],local_frame="block")
        old,new = self.root/"old.db",self.root/"new.db"
        kw = dict(source="synthetic",analysis="follower_stream",revision="test")
        segment_store.create(old,dict(job,steps=steps[:3]),**kw)
        segment_store.advance(old,revision="test")
        branch = follower_remesh.from_archive(old,1,rebuilt=rebuilt,edit=edit)
        segment_store.create(new,dict(branch["job"],steps=[steps[1]]),**kw)
        segment_store.advance(new,revision="test")
        for field in ("current_m","temperature_K","displacement_m"):
            a = hc.branch_probe(old,new,1,body="shoe",field=field,point_m=[.0075,.005,.015],
                                site="inside",edit=edit)
            report = self.resumed(dict(left=a,right=a))
            self.assertEqual(report["compared_s"],2)
            self.assertEqual(report["left"]["parts"][1]["restart_s"],2)
            self.assertEqual(report["left"]["samples"],3)
            jump, = report["left"]["jumps"]
            self.assertEqual(jump["time_s"],2)
            if field=="current_m":
                self.assertLess(max(map(abs,jump["difference"])),1e-14)
            self.assertEqual(report["rms"],0.)
        edit["new_material"]["shoe"] = "Cu"
        with self.assertRaisesRegex(ValueError,"replaced"):
            hc.branch_probe(old,new,1,body="shoe",field=field,point_m=[.0075,.005,.015],
                            site="inside",edit=edit)

    def test_joint_energy_window(self):
        rows = [(0,10,True),(1,20,True),(2,30,True),(3,60,True)]
        a = self.sensor("ramp",rows,"J",kind="cumulative")
        lines = a["path"].read_text().splitlines()
        for i in range(4):
            lines[i+1] = json.dumps(dict(json.loads(lines[i+1]),temperature=300+2*i,
                                          enable=int(i<3),pressure=10-i))
        a["path"].write_text("\n".join(lines))
        b = self.sensor("interval",[(i/4,2.5,True) for i in range(13)],"J",kind="interval")
        a.update(conditions=[dict(path="temperature",min=301),dict(path="pressure",min=8.25),
                             dict(path="enable",hold="end",min=1)])
        r = self.resumed(dict(left=a,right=b,gates=[[[.5,1.75],[1,2.25]],[[0,3],[0,3]]]))
        self.assertEqual(r["left_integral"],[12.5])
        self.assertEqual(r["compared_s"],1.25)
        self.assertEqual(r["left"]["outside_s"],1.75)
        self.assertEqual(r["gates"][0]["difference"],[0.])
        self.assertIsNone(r["gates"][1]["difference"])
        a["conditions"].pop(1)
        self.assertEqual(hc.compare(a,b)["left_integral"],[15])
        with self.assertRaisesRegex(ValueError,"condition"):
            hc.compare(dict(a,conditions=[dict(path="temperature",min=301,max=300)]),b)

    def test_clocks(self):
        import os
        a = self.sensor("a",[(0,0,True),(6,60,True)],"J",kind="cumulative")
        b = self.sensor("b",[(0,0,True),(6,60,True)],"J",kind="cumulative")
        c = dict(name="force",source="synthetic",unit="N",offset_s=1,min=1,
                 samples=[[0,0],[1,2],[2,0],[3,2],[4,0]])
        a.update(controls=[c],audit=True)
        r = self.resumed(dict(left=a,right=b,gates=[[[1.5,2.5],[0,1]]]))
        self.assertEqual(r["left_integral"],[20.])
        self.assertEqual(r["gates"][0]["difference"],[0.])
        self.assertEqual(r["left"]["control_missing_s"],2.)
        token = hc.compare(a,b,budget=1)["checkpoint"]
        p = a["path"]
        old = p.stat()
        p.write_text(p.read_text().replace('"y": 0','"y": 1'))
        os.utime(p,ns=(old.st_atime_ns,old.st_mtime_ns))
        with self.assertRaisesRegex(ValueError,"audited"):
            hc.compare(a,b,checkpoint=token)

    def test_loss(self):
        from test_follower_edit import setup
        from os_physics import follower_remesh
        job,steps,rebuilt,edit = setup()
        old = self.root/"old.db"
        kw = dict(source="synthetic",analysis="follower_stream",revision="test")
        segment_store.create(old,dict(job,steps=steps[:3]),**kw)
        segment_store.advance(old,revision="test")
        branches = []
        path = old
        for i,shift in enumerate((.005,0)):
            rebuilt["bodies"]["shoe"]["mesh"]["placement"] = dict(
                axes=[[1,0,0],[0,1,0],[0,0,1]],origin_m=[shift,0,0],local_frame="block")
            branch = follower_remesh.from_archive(path,1,rebuilt=rebuilt,edit=edit)
            path = self.root/f"new{i}.db"
            segment_store.create(path,dict(branch["job"],steps=[steps[1]]*2),**kw)
            segment_store.advance(path,revision="test")
            branches.append(dict(path=path,index=1,edit=edit))
        for x,duration in ((.002,1),(.0075,5)):
            a = hc.lineage_probe(old,branches,body="shoe",point_m=[x,.005,.015],
                                 field="temperature_K",site="tip",material="Al")
            a["audit"] = True
            r = self.resumed(dict(left=a,right=a))
            self.assertEqual(r["compared_s"],duration)
            self.assertEqual(len(r["left"]["jumps"]),2)
            if x==.002:
                self.assertIsNone(r["left"]["jumps"][0]["after"])
                self.assertEqual(r["left"]["missing"],4)

    def test_partition_lifetimes(self):
        from test_partition_edit import job
        from os_physics import partition_edit
        j = job()
        r = partition_edit.solve(**j)
        back = partition_edit.solve(**dict(j,reference=j["rebuilt"],rebuilt=j["reference"],
                                           fields=r["fields"]))
        events = [dict(r,time_s=1),dict(back,time_s=2)]
        b = hc.material_history(events,point="b")
        self.assertEqual(b["generations"],2)
        self.assertEqual([e["before_id"] for e in b["events"]],[1,None])
        self.assertEqual([e["after_id"] for e in b["events"]],[None,2])
        self.assertEqual([e["jump"] for e in b["events"]],[None,None])
        c = hc.material_history(events,point="c")
        self.assertAlmostEqual(c["events"][0]["jump"]["temperature_K"],0)
        with self.assertRaisesRegex(ValueError,"intervening"):
            hc.material_history([events[0],dict(r,time_s=2)],point="b")
