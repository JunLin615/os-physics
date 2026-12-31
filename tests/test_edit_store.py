import json
import os
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from os_physics import examples, history_compare as hc, project, segment_store as store


class Edits(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = str(Path(work.name)/"run.db")

    def archive(self, name, job):
        store.create(self.path,job,analysis=name,revision="demo",source="synthetic")
        a = store.advance(self.path,revision="demo",budget=1)
        self.assertFalse(a["complete"])
        b = store.advance(self.path,revision="demo",checkpoint=a["checkpoint"])
        self.assertTrue(b["complete"])
        self.assertTrue(store.advance(self.path,revision="demo",replay=True)["complete"])

    def test_wear(self):
        name = "follower_wear"
        job = examples.load("analysis/"+name)
        self.archive(name,job)
        last = store.sample(self.path,1)["result"]
        self.assertEqual(last["job"],project.run(job,name)["job"])
        side = dict(path=self.path,field="ledger/slip_J",site="slide",unit="J",kind="interval")
        self.assertAlmostEqual(hc.compare(side,side)["left_integral"][0],24e-6)

        for depth,seconds in ((.015,2.),(.01,1.)):
            site = dict(path=self.path,site="pad",unit="K",field="temperature_K",
                        body="shoe",wear_material="pad",location="nodes",point_m=[.005,.005,depth])
            report = hc.compare(site,site,budget=1)
            while not report["complete"]:
                report = hc.compare(site,site,budget=1,checkpoint=report["checkpoint"])
            self.assertEqual(report["compared_s"],seconds)
            self.assertEqual(report["left"]["missing"],int(depth==.01))
        with self.assertRaisesRegex(ValueError,"material mismatch"):
            hc.compare(site,dict(site,wear_material="rail"))

    def test_material(self):
        name = "partition_history"
        job = examples.load("analysis/"+name)
        job["edits"][1]["advance"] = dict(source="synthetic",substeps=4,
            conductivity_W_mK=dict(A=1,B=3),
            interfaces=[dict(sides=[["bar","A"],["bar","B"]],W_m2K=2)],
            material={m:dict(E_Pa=1e8,nu=.25,alpha_per_K=1e-5) for m in "AB"},
            cell_power_W=[1,0],fixed=[0,1,2,4,5,8])
        self.archive(name,job)
        history = project.run(job,name)["history"]
        self.assertEqual(store.sample(self.path,1)["result"]["history"],history[1:])
        side = dict(path=self.path,field="temperature_K",site="bar",unit="K",
                    material_point="first",audit_indices=[0])
        a,b = [history[i]["lineage"]["first"][key]["temperature_K"]
               for i,key in enumerate(("after","before"))]
        sensor = Path(self.path+".jsonl")
        rows = [dict(source="synthetic",frame="bench",revision="demo",
                     fields=dict(K=dict(unit="K",site="bar"))),
                dict(time_s=0,K=a),dict(time_s=.25,K=.75*a+.25*b),dict(time_s=1,K=b)]
        sensor.write_text("".join(json.dumps(r)+"\n" for r in rows))
        other = dict(path=str(sensor),field="K",site="bar",unit="K",offset_s=1)
        r = hc.compare(side,other,budget=1)
        checkpoint = r["checkpoint"]
        while not r["complete"]:
            r = hc.compare(side,other,budget=1,checkpoint=r["checkpoint"])
        self.assertAlmostEqual(r["left_integral"][0],(a+b)/2)
        self.assertAlmostEqual(r["right_integral"][0],(a+b)/2)
        missing = dict(side,material_point="b")
        self.assertEqual(hc.compare(missing,other)["compared_s"],0.)
        with sqlite3.connect(self.path) as db:
            raw = db.execute("SELECT raw FROM results WHERE i=0").fetchone()[0]
            key = store._header(db)[1]
        row = json.loads(raw)
        row["solve_s"] += 1
        raw = json.dumps(row)
        with sqlite3.connect(self.path) as db:
            db.execute("UPDATE results SET raw=?,digest=? WHERE i=0",(raw,store._digest(key+"0"+raw)))
        os.utime(self.path,ns=(0,checkpoint["state"]["a"]["stamp"][1]))
        with self.assertRaisesRegex(ValueError,"sampled segment"):
            hc.compare(side,other,checkpoint=checkpoint)

    def test_contact_samples(self):
        job = examples.load("analysis/partition_contact")
        self.archive("partition_history",job)
        side = dict(path=self.path,material_point="base",field="temperature_K",
                    unit="K",site="base",contact_samples=True,audit=True)
        result = hc.compare(side,side,budget=1)
        while not result["complete"]:
            result = hc.compare(side,side,budget=1,checkpoint=result["checkpoint"])
        self.assertEqual(result["left"]["samples"],3)
        a = store.sample(self.path,0)["result"]["history"][0]["lineage"]["base"]["after"]
        b,c = store.sample(self.path,1)["result"]["history"][0]["interval"]["contact_steps"]
        self.assertAlmostEqual(result["left_integral"][0],
            (a["temperature_K"]+2*b["temperature_K"][0]+c["temperature_K"][0])/4)
