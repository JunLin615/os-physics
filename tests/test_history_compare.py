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
