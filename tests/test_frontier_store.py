from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics import examples, frontier_store as store, study


class Storage(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.path = Path(root.name)/"cases.sqlite"
        self.job = dict(base=examples.load("thermal"),designs={"good":{}, "bad":{"links/0/2":-1}},
                        scenarios={"on":{}},ranges={"power_W/0":[1,6,6]},
                        metrics={"T":dict(unit="K",goal="min",path="fields/temperature_K/0")})
        self.spec = dict(self.job,source="synthetic",revision="v1")

    def test_time_budget(self):
        with self.assertRaisesRegex(ValueError,"time_budget"):
            store.advance(self.path,time_budget_s=float("nan"),**self.spec)
        self.assertFalse(self.path.exists())
        state = store.advance(self.path,time_budget_s=0,interleave=True,**self.spec)
        self.assertEqual(state["added"],0)
        with patch.object(store,"monotonic",side_effect=[0,0,2,3]):
            state = store.resume(self.path,revision="v1",time_budget_s=1)
        self.assertEqual((state["added"],state["overrun_s"]),(1,2))
        self.assertEqual(state["stopped"],"time_budget_s")
        store.resume(self.path,revision="v1")
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_refine_clock(self):
        for whole in (False,True):
            path = self.path.with_name(str(whole))
            store.advance(path,interleave=True,budget=0,**self.spec)
            with patch.object(store,"monotonic",side_effect=[0,0,0,2,2]):
                state = store.refine(path,revision="v1",time_budget_s=1,budget=6,
                                     whole_levels=whole)
            self.assertEqual(state["stopped"],"time_budget_s")
            self.assertEqual(state["completed"],2 if whole else 1)
            self.assertEqual(state["overrun_s"],1)
            store.refine(path,revision="v1",budget=12)
            self.assertEqual(store.report(path),study.frontier(**self.job))

    def test_interruption(self):
        path = self.path
        self.assertEqual(store.advance(path,budget=2,**self.spec)["completed"],2)
        with self.assertRaises(FileExistsError):
            store.advance(path,**self.spec)
        with self.assertRaisesRegex(ValueError,"changed"):
            store.advance(path,resume=True,**dict(self.spec,revision="v2"))
        original = study._Grid.evaluate
        calls = []
        def solve(grid,i):
            calls.append(i)
            if i == 4:
                raise KeyboardInterrupt
            return original(grid,i)
        with patch.object(study._Grid,"evaluate",solve), self.assertRaises(KeyboardInterrupt):
            store.advance(path,resume=True,**self.spec)
        self.assertEqual(calls,[2,3,4])
        self.assertEqual(store.page(path,start=2)["next"],4)
        with self.assertRaisesRegex(ValueError,"incomplete"):
            store.report(path)
        self.assertEqual(store.advance(path,resume=True,**self.spec)["added"],8)
        direct = study.frontier(**self.job)
        with patch.object(study._Grid,"evaluate",side_effect=AssertionError):
            self.assertEqual(store.advance(path,resume=True,**self.spec)["added"],0)
            self.assertEqual(store.report(path),direct)
        self.assertIn("error",store.page(path,start=6,limit=1)["rows"][0]["result"])

    def test_local_integrity(self):
        store.advance(self.path,**self.spec)
        db = sqlite3.connect(self.path)
        self.addCleanup(db.close)
        with db:
            db.execute("UPDATE samples SET result='{}' WHERE idx=1")
        self.assertEqual(store.page(self.path,start=10)["next"],12)
        with self.assertRaisesRegex(ValueError,"checksum"):
            store.report(self.path)

    def test_screen(self):
        self.spec["meshes"] = dict(a={},b={"links/1/2":1})
        self.spec["scenarios"]["second"] = {}
        store.advance(self.path,**self.spec)
        limited = dict(T=dict(self.job["metrics"]["T"],max=307))
        with patch.object(study._Grid,"evaluate",side_effect=AssertionError):
            self.assertEqual(store.screen(self.path)["frontier"],["good"])
            result = store.screen(self.path,metrics=limited)
            self.assertEqual(result["frontier"],[])
            row = result["designs"]["good"]
            self.assertEqual(row["status"],"unresolved")
            self.assertEqual(row["counts"]["mesh_disagreement"],2)
            self.assertEqual(row["witnesses"]["mesh_disagreement"]["indices"],[5,11])
            self.assertEqual(row["worst"]["T"]["index"],11)
            self.assertEqual(result["designs"]["bad"]["counts"]["incomplete"],12)
            limited["T"]["max"] = 305
            self.assertEqual(store.screen(self.path,metrics=limited)["designs"]["good"]["status"],"violated")
            limited["T"]["unit"] = "C"
            with self.assertRaisesRegex(ValueError,"units"):
                store.screen(self.path,metrics=limited)
        run = store.recover(self.path,11,revision="v1")
        self.assertEqual(run["saved"]["index"],11)
        self.assertAlmostEqual(run["fields"]["temperature_K"][0],308)

    def test_cli(self):
        import io
        import json
        def run(command,*args,code=0):
            with patch("sys.argv",["store",command,str(self.path),*args]), \
                    patch("sys.stdout",io.StringIO()) as out, patch("sys.stderr",io.StringIO()) as err:
                self.assertEqual(store.main(),code)
                return json.loads((err if code else out).getvalue())
        with patch("sys.stdin",io.StringIO(json.dumps(self.job))):
            self.assertEqual(run("start","-","--source","demo","--revision","v","--budget","1")["added"],1)
        self.assertIn("error",run("resume","--revision","wrong",code=2))
        self.assertEqual(run("resume","--revision","v")["added"],11)
        self.assertEqual(run("page","--start","10","--fields","next"),{"next":12})
        self.assertEqual(run("screen","--fields","frontier"),{"frontier":["good"]})
        self.assertAlmostEqual(run("recover","5","--revision","v","--fields",
                                   "fields/temperature_K/0")["fields/temperature_K/0"],306)

    def test_paired_reversal(self):
        # First branch has lower thermal resistance, but a warmer bath.
        self.spec["designs"].update(warm={"links/0/2":6,"fixed_K/2":300.5})
        self.spec["metrics"]["conductance"] = dict(path="inputs/links/0/2",unit="W/K",goal="max")
        store.advance(self.path,**self.spec)
        report = store.paired(self.path,"good")["designs"]
        row = report["warm"]["T"]
        self.assertTrue(row["reversal"])
        self.assertAlmostEqual(row["minimum"]["gain"],-1/3)
        self.assertAlmostEqual(row["maximum"]["gain"],.5)
        self.assertEqual(row["minimum"]["indices"],[0,12])
        self.assertEqual(row["maximum"]["indices"],[5,17])
        self.assertEqual(report["warm"]["conductance"]["better"],6)
        self.assertEqual(report["bad"]["T"]["missing"],6)
        self.assertFalse(report["bad"]["T"]["complete"])
        self.assertIsNone(report["bad"]["T"]["minimum"])

    def test_groups(self):
        job = dict(self.job,designs={"first":{},"second":{}},
                   groups=dict(sink=dict(a={"links/1/2":1},b={}),
                               lot=dict(cold={"fixed_K/2":300,"links/0/2":3},
                                        hot={"fixed_K/2":310,"links/0/2":6})))
        store.advance(self.path,source="test",revision="1",**job)
        self.assertEqual(store.page(self.path)["total"],48)
        self.assertEqual(store.report(self.path),study.frontier(**job))
        witness = store.screen(self.path)["designs"]["first"]["worst"]["T"]
        self.assertEqual(witness["select"],["first","on","base",5,"hot","a"])
        self.assertAlmostEqual(witness["value"],317)
        case = study.frontier(**job,select=witness["select"])
        self.assertEqual(case["inputs"]["links"][0][2],6)
        self.assertEqual(store.paired(self.path,"first")["designs"]["second"]["T"]["tied"],24)
        job["groups"]["sink"]["a"]["links/0/2"] = 7
        with self.assertRaisesRegex(ValueError,"overlapping"):
            study.frontier(**job)

    def test_runtime(self):
        store.advance(self.path,budget=1,**self.spec)
        self.assertIn("numpy",store.page(self.path)["environment"]["packages"])
        with patch.object(store,"_environment",return_value={}):
            with self.assertRaisesRegex(ValueError,"environment"):
                store.resume(self.path,revision="v1")
            with self.assertRaisesRegex(ValueError,"environment"):
                store.recover(self.path,0,revision="v1")
        with patch("os_physics.project.run",return_value={"temperature_K":[999]}):
            with self.assertRaisesRegex(ValueError,"summary changed"):
                store.recover(self.path,0,revision="v1")
        self.assertTrue(store.recover(self.path,0,revision="v1")["summary_verified"])

    def test_legacy(self):
        import json
        store.advance(self.path,budget=0,**self.spec)
        db = sqlite3.connect(self.path)
        self.addCleanup(db.close)
        data = json.loads(db.execute("SELECT description FROM study").fetchone()[0])
        del data["environment"]
        raw = store._dump(data)
        with db:
            db.execute("UPDATE study SET description=?,digest=?",(raw,store._digest(raw)))
        store.resume(self.path,revision="v1",budget=1)
        self.assertIsNone(store.recover(self.path,0,revision="v1")["environment"])

    def test_shards(self):
        a,b,c = [self.path.with_name(name) for name in "abc"]
        store.advance(a,shard=[0,5],**self.spec)
        store.advance(b,shard=[5,12],budget=1,**self.spec)
        self.assertEqual(store.page(b)["rows"][0]["index"],5)
        with self.assertRaisesRegex(ValueError,"complete"):
            store.merge(self.path,[a,b])
        store.resume(b,revision="v1")
        with self.assertRaisesRegex(ValueError,"overlap"):
            store.merge(self.path,[a,a,b])
        store.advance(c,shard=[5,12],**dict(self.spec,source="other"))
        with self.assertRaisesRegex(ValueError,"differ"):
            store.merge(self.path,[a,c])
        with self.assertRaises(ValueError):
            store.screen(a)
        self.assertFalse(self.path.exists())
        with patch.object(study._Grid,"evaluate",side_effect=AssertionError):
            store.merge(self.path,[b,a])
            with self.assertRaises(FileExistsError):
                store.merge(self.path,[a,b])
        self.assertEqual(store.report(self.path),study.frontier(**self.job))
        self.assertTrue(store.recover(self.path,5,revision="v1")["summary_verified"])

    def test_broken_shard(self):
        a = self.path.with_name("all")
        store.advance(a,shard=[0,12],**self.spec)
        db = sqlite3.connect(a)
        self.addCleanup(db.close)
        with db:
            db.execute("DELETE FROM samples WHERE idx=11")
        with self.assertRaisesRegex(ValueError,"checksum"):
            store.merge(self.path,[a])
        self.assertFalse(self.path.exists())

    def test_provisional(self):
        self.spec.update(meshes=dict(a={},b={}),designs=dict(cool={},hot={"fixed_K/2":310},unknown={}))
        store.advance(self.path,budget=13,**self.spec)
        with self.assertRaisesRegex(ValueError,"incomplete"):
            store.screen(self.path)
        metrics = dict(T=dict(self.job["metrics"]["T"],max=307))
        r = store.screen(self.path,metrics=metrics,provisional=True)
        self.assertNotIn("frontier",r)
        self.assertEqual(r["provisional_frontier"],["cool"])
        self.assertEqual(r["possible_challengers"],["unknown"])
        row = r["designs"]["hot"]
        self.assertEqual(row["already_dominated_by"],["cool"])
        self.assertEqual(row["pending_samples"],11)
        self.assertEqual(row["counts"]["pending_violations"],1)
        self.assertEqual(row["status"],"unresolved")
        self.assertFalse(row["mesh_disagreement"])
        store.resume(self.path,revision="v1",budget=6)
        r = store.screen(self.path,metrics=metrics,provisional=True)
        self.assertEqual(r["designs"]["hot"]["status"],"violated")
        store.resume(self.path,revision="v1")
        r = store.screen(self.path,metrics=metrics,provisional=True)
        self.assertEqual(r["provisional_frontier"],store.screen(self.path,metrics=metrics)["frontier"])
        self.assertEqual(r["possible_challengers"],[])

    def test_round_robin(self):
        self.spec.update(meshes=dict(a={},b={}),designs=dict(a={},b={},c={}))
        store.advance(self.path,budget=4,interleave=True,**self.spec)
        self.assertEqual([r["index"] for r in store.page(self.path)["rows"]],[0,12,24,1])
        self.assertEqual(store.recover(self.path,24,revision="v1")["saved"]["index"],24)
        partial = store.screen(self.path,provisional=True)
        self.assertEqual([r["pending_samples"] for r in partial["designs"].values()],[10,11,11])
        store.resume(self.path,budget=15,revision="v1")
        self.assertEqual(store.page(self.path,start=18)["rows"][0]["index"],6)
        store.resume(self.path,revision="v1")
        self.assertEqual(store.report(self.path),study.frontier(**dict(self.job,
                         meshes=self.spec["meshes"],designs=self.spec["designs"])))
        self.assertEqual(store.paired(self.path,"a")["designs"]["c"]["T"]["tied"],12)

    def test_sparse_reuse(self):
        a,b,c = [self.path.with_name(name) for name in "abc"]
        self.spec["meshes"] = dict(a={},b={})
        store.advance(a,shard=[2,5],budget=2,**self.spec)
        store.advance(b,shard=[7,13],**self.spec)
        store.reuse(self.path,[a,b,a],retry=True)
        self.assertEqual(store.page(self.path)["completed"],7)
        self.assertIn("error",store.page(b)["rows"][-1]["result"])
        metrics = dict(T=dict(self.job["metrics"]["T"],max=300))
        row = store.screen(self.path,provisional=True,metrics=metrics)["designs"]["good"]
        self.assertEqual(row["counts"]["pending_violations"],3)
        self.assertEqual(row["counts"]["violated"],2)
        store.resume(self.path,revision="v1",budget=2)
        store.reuse(c,[self.path])
        self.assertEqual(store.page(c,start=7)["rows"][1]["index"],12)
        self.assertEqual(store.resume(c,revision="v1")["added"],15)
        self.assertEqual(store.report(c),study.frontier(**self.job,meshes=self.spec["meshes"]))

    def test_retry_preserves_original(self):
        a = self.path.with_name("a")
        with patch("os_physics.project.run",return_value={"temperature_K":[None]}):
            store.advance(a,budget=1,**self.spec)
        self.assertEqual(store.reuse(self.path,[a],retry=True)["skipped_records"],1)
        store.resume(self.path,revision="v1",budget=1)
        self.assertEqual(store.page(a)["rows"][0]["result"]["missing"],["T"])
        with self.assertRaisesRegex(ValueError,"conflicting"):
            store.reuse(self.path.with_name("conflict"),[self.path,a])

    def test_cache_selected(self):
        store.advance(self.path,budget=2,interleave=True,**dict(self.spec,designs=dict(a={},b={})))
        first = store.recover(self.path,6,revision="v1",cache=True)
        self.assertFalse(first["cache_hit"])
        self.assertIn("linear_algebra_build",first["field_runtime"])
        with patch("os_physics.project.run",side_effect=AssertionError):
            second = store.recover(self.path,6,revision="v1",cache=True)
            self.assertEqual(dict(first,cache_hit=True),second)
            with self.assertRaises(AssertionError):
                store.recover(self.path,6,revision="v1")
        db = sqlite3.connect(self.path)
        self.addCleanup(db.close)
        with db:
            db.execute("UPDATE field_cache SET payload='{}'")
        with self.assertRaisesRegex(ValueError,"checksum"):
            store.recover(self.path,6,revision="v1",cache=True)
        self.assertEqual(store.page(self.path)["completed"],2)

    def test_chunks(self):
        store.advance(self.path,budget=1,**self.spec)
        field = "temperature_K"
        store.partition(self.path,0,field,revision="v1",chunk=2)
        expected = store.recover(self.path,0,revision="v1")["fields"][field]
        with patch("os_physics.project.run",side_effect=AssertionError), patch.object(
                store,"_environment",return_value={}):
            page = store.slice_field(self.path,0,field,start=1,limit=2)
            self.assertEqual(page["rows"],expected[1:3])
            self.assertEqual(page["next"],3)
            self.assertFalse(store.slice_field(self.path,0,field,start=len(expected))["rows"])
        db = sqlite3.connect(self.path)
        self.addCleanup(db.close)
        with db:
            db.execute("UPDATE field_pages SET payload='[]' WHERE start=2")
        self.assertEqual(store.slice_field(self.path,0,field,limit=2)["rows"],expected[:2])
        with self.assertRaisesRegex(ValueError,"checksum"):
            store.slice_field(self.path,0,field)

    def test_recheck(self):
        from os_physics import project
        store.advance(self.path,budget=1,**self.spec)
        field = "temperature_K"
        store.partition(self.path,0,field,revision="v1",chunk=1)
        before = self.path.read_bytes()
        solve = project.run
        def changed(*args):
            result = solve(*args)
            result[field][0] += 1
            result[field][2] -= 2
            return result
        with patch("os_physics.project.run",side_effect=changed):
            report = store.recheck(self.path,0,revision="v2",field=field)
        self.assertFalse(report["summary_equal"])
        self.assertEqual(report["comparison"]["peak"]["indices"],[2])
        self.assertEqual(report["comparison"]["peak"]["absolute"],2)
        self.assertEqual(report["changes"]["T"],dict(unit="K",change=1))
        self.assertEqual(self.path.read_bytes(),before)

    def test_adaptive_range(self):
        spec = dict(self.spec,designs=dict(a={},b={}),meshes=dict(x={},y={}),
                    ranges={"power_W/0":[0,8,9]})
        spec["metrics"]["P"] = dict(path="inputs/power_W/0",unit="W",max=6)
        store.advance(self.path,interleave=True,budget=0,**spec)
        r = store.refine(self.path,revision="v1",budget=13)
        self.assertEqual([p["level"] for p in r["proposals"]],[0,8,4,6])
        self.assertEqual(r["proposals"][-1]["reason"],"limit_crossing")
        r = store.refine(self.path,revision="v1",budget=7)
        self.assertEqual([p["level"] for p in r["proposals"]],[6,7])
        self.assertEqual(r["proposals"][0]["reason"],"complete_peers")
        self.assertEqual(store.screen(self.path,provisional=True)["completed"],20)
        self.assertEqual(store.resume(self.path,revision="v1")["added"],16)
        self.assertEqual(store.report(self.path)["frontier"],[])

    def test_adaptive_surface(self):
        spec = dict(self.spec,designs=dict(a={},b={}),groups={"sink":{"x":{},"y":{}}},
                    ranges={"power_W/0":[0,8,9],"fixed_K/2":[300,302,3]})
        spec["metrics"]["P"] = dict(path="inputs/power_W/0",unit="W",max=6)
        store.advance(self.path,interleave=True,budget=0,**spec)
        r = store.refine(self.path,revision="v1",budget=17)
        self.assertEqual([p["level"] for p in r["proposals"]],
                         [[0,0],[0,8],[2,0],[2,8],[0,4]])
        self.assertEqual(r["proposals"][-1]["reason"],"limit_crossing")
        r = store.refine(self.path,revision="v1",budget=100)
        self.assertEqual(r["proposals"][0],dict(level=[0,4],reason="complete_peers",added=3))
        self.assertEqual(r["completed"],108)
        self.assertEqual(store.report(self.path),study.frontier(**{k:v for k,v in spec.items()
                          if k not in ("source","revision")}))

    def test_star_budget(self):
        spec = dict(self.spec, designs=dict(a={}, b={}),
                    ranges={"power_W/0":[0,8,9], "fixed_K/2":[300,302,3],
                            "links/0/2":[2,4,3], "links/1/2":[1,2,3], "power_W/1":[0,1,2]})
        spec["metrics"]["P"] = dict(path="inputs/power_W/0", unit="W", max=6)
        store.advance(self.path, interleave=True, budget=0, **spec)
        def run(budget):
            return store.refine(self.path, revision="v1", budget=budget, strategy="star")
        first = run(21)
        self.assertEqual(first["proposals"][0]["level"], [1,1,1,4,0])
        self.assertEqual(first["proposals"][-1]["level"], [1,1,1,6,0])
        self.assertEqual(first["proposals"][-1]["reason"], "limit_crossing")
        following = run(5)
        self.assertEqual([p["reason"] for p in following["proposals"]],
                         ["complete_peers","limit_crossing","spread"])
        self.assertEqual(store.screen(self.path, provisional=True)["provisional_frontier"], [])
        store.resume(self.path, revision="v1")
        self.assertEqual(store.report(self.path), study.frontier(**{k:v for k,v in spec.items()
                          if k not in ("source","revision")}))

    def test_star_completion(self):
        spec = dict(self.spec, ranges={"power_W/0":[0,8,3], "fixed_K/2":[300,302,3]})
        store.advance(self.path, interleave=True, budget=0, **spec)
        result = store.refine(self.path, revision="v1", budget=100, strategy="star")
        self.assertEqual(result["completed"], 18)
        self.assertEqual(store.report(self.path), study.frontier(**{k:v for k,v in spec.items()
                          if k not in ("source","revision")}))

    def test_capture(self):
        field = "temperature_K"
        spec = dict(self.spec, capture={field:2}, interleave=True)
        store.advance(self.path, budget=0, **spec)
        write = store._write_pages
        def fail(*args):
            write(*args)
            raise KeyboardInterrupt
        with patch.object(store,"_write_pages",fail), self.assertRaises(KeyboardInterrupt):
            store.resume(self.path, revision="v1", budget=1)
        self.assertEqual(store.page(self.path)["completed"],0)
        store.refine(self.path, revision="v1", budget=2)
        store.resume(self.path, revision="v1")
        with sqlite3.connect(self.path) as db:
            self.assertFalse(db.execute("SELECT 1 FROM sqlite_master WHERE name='field_cache'").fetchone())
        with patch("os_physics.project.run",side_effect=AssertionError):
            for index in range(6):
                part = store.slice_field(self.path,index,field,start=1,limit=2)
                self.assertTrue(part["captured"])
                self.assertEqual(part["next"],3)
                self.assertAlmostEqual(part["rows"][0],300+(index+1)/1.5)
        check = store.recheck(self.path,0,revision="v2",field=field)
        self.assertEqual(check["comparison"]["peak"]["absolute"],0.)
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_reuse_capture(self):
        field = "temperature_K"
        a,b = self.path.with_name("a"),self.path.with_name("b")
        spec = dict(self.spec,capture={field:2})
        store.advance(a,shard=[2,8],**spec)
        store.advance(b,interleave=True,budget=7,**spec)
        with patch("os_physics.project.run",side_effect=AssertionError):
            store.reuse(self.path,[a,b],keep_capture=True,retry=True)
            self.assertEqual(store.slice_field(self.path,2,field),store.slice_field(a,2,field))
        self.assertEqual(store.resume(self.path,revision="v1")["added"],6)
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_reuse_page_conflict(self):
        a,b = self.path.with_name("a"),self.path.with_name("b")
        spec = dict(self.spec,capture={"temperature_K":2},budget=1)
        store.advance(a,**spec)
        write = store._write_pages
        def altered(db,prefix,meta,values):
            write(db,prefix,meta,values[:-1]+[299.])
        with patch.object(store,"_write_pages",altered):
            store.advance(b,**spec)
        with self.assertRaisesRegex(ValueError,"conflicting field values"):
            store.reuse(self.path,[a,b],keep_capture=True)
        self.assertFalse(self.path.exists())

    def test_merge_capture(self):
        field = "temperature_K"
        a,b = self.path.with_name("a"),self.path.with_name("b")
        spec = dict(self.spec,capture={field:2})
        store.advance(a,shard=[0,3],**spec)
        store.advance(b,shard=[3,12],budget=1,**spec)
        before = store.slice_field(b,3,field,start=1)
        with self.assertRaisesRegex(ValueError,"outside"):
            store.slice_field(b,0,field)
        store.resume(b,revision="v1")
        with patch("os_physics.project.run",side_effect=AssertionError):
            store.merge(self.path,[b,a])
            self.assertEqual(before,store.slice_field(self.path,3,field,start=1))
            with self.assertRaisesRegex(ValueError,"failed solve"):
                store.slice_field(self.path,6,field)
        self.assertEqual(store.report(self.path),study.frontier(**self.job))
        self.assertEqual(store.recheck(self.path,4,revision="v1",field=field)["comparison"]["peak"]["absolute"],0)

    def test_merge_damaged_pages(self):
        a = self.path.with_name("a")
        store.advance(a,shard=[0,12],capture={"temperature_K":2},**self.spec)
        with sqlite3.connect(a) as db:
            db.execute("UPDATE field_pages SET payload='[]' WHERE idx=5 AND start=2")
        with self.assertRaisesRegex(ValueError,"chunk checksum"):
            store.merge(self.path,[a])
        self.assertFalse(self.path.exists())

    def test_mesh_boundary(self):
        spec = dict(self.spec,designs={"a":{}},meshes={"x":{},"y":{"links/0/2":1}},
                    ranges={"power_W/0":[0,8,9]})
        spec["metrics"]["T"]["max"] = 309
        store.advance(self.path,interleave=True,budget=0,**spec)
        def run(n):
            return store.refine(self.path,revision="v1",budget=n,strategy="mesh")["proposals"]
        self.assertEqual(run(7)[-1],dict(level=6,reason="mesh_boundary",added=1))
        self.assertEqual(run(3),[dict(level=6,reason="complete_peers",added=1),
                                 dict(level=5,reason="mesh_boundary",added=2)])
        self.assertEqual(run(2),[dict(level=7,reason="mesh_split",added=2)])
        run(100)
        self.assertEqual(store.report(self.path),study.frontier(**{k:v for k,v in spec.items()
                          if k not in ("source","revision")}))

    def test_mesh_matched_peers(self):
        spec = dict(self.spec,designs={"a":{}},meshes={"x":{},"y":{}},
                    groups={"sink":{"cold":{},"hot":{"fixed_K/2":320}}})
        spec["metrics"]["T"]["max"] = 310
        store.advance(self.path,interleave=True,budget=0,**spec)
        rows = store.refine(self.path,revision="v1",budget=13,strategy="mesh")["proposals"]
        self.assertEqual(rows[-1]["reason"],"spread")

    def test_gain_stop(self):
        spec = dict(self.spec,designs={"a":{}},meshes={"x":{},"y":{"links/0/2":1}},
                    ranges={"power_W/0":[0,8,9]})
        spec["metrics"]["T"]["max"] = 309
        store.advance(self.path,interleave=True,budget=0,**spec)
        def run(n):
            return store.refine(self.path,revision="v1",budget=n,strategy="gain",
                                min_gain=1,whole_levels=True)
        first = run(7)
        self.assertEqual((first["completed"],first["needed"],first["stopped"]),(6,2,"budget"))
        self.assertEqual(first["pending"]["gain"],1.5)
        second = run(20)
        self.assertEqual(second["proposals"][0],dict(first["pending"],added=2))
        self.assertEqual((second["completed"],second["stopped"]),(8,"min_gain"))
        self.assertEqual(second["pending"]["gain"],.5)
        self.assertEqual(store.resume(self.path,revision="v1")["completed"],18)

    def test_review_shards(self):
        a,b = self.path.with_name("a"),self.path.with_name("b")
        paths = ["temperature_K","link_W"]
        spec = dict(self.spec,capture=dict.fromkeys(paths,1))
        store.advance(a,shard=[1,5],budget=3,**spec)
        store.advance(b,shard=[3,9],budget=4,**dict(spec,revision="v2"))
        options = dict(indices=[0,1,3,5,6,7],field=paths,revision="current")
        self.assertEqual(store.review(a,[b],time_budget_s=0,**options)["pending"],options["indices"])
        from os_physics import project
        with patch.object(project,"run",wraps=project.run) as solve:
            rows = store.review(a,[b],**options)["rows"]
        self.assertEqual(solve.call_count,4)
        self.assertEqual([len(r["copies"]) for r in rows],[0,1,2,1,1,0])
        self.assertEqual(rows[4]["status"],"error")
        self.assertIn("error",rows[4]["copies"][0]["saved"])
        for copy in rows[2]["copies"]:
            self.assertTrue(copy["summary_equal"])
            self.assertEqual([c["peak"]["absolute"] for c in copy["comparisons"]],[0,0])
        with sqlite3.connect(b) as db:
            db.execute("UPDATE field_pages SET payload='[]' WHERE idx=3 AND field='link_W' AND start=1")
        with self.assertRaisesRegex(ValueError,"chunk checksum"):
            store.review(a,[b],**options)

class RateStudy(unittest.TestCase):
    def test_cost_changes_order(self):
        # At 0 and 8 W meshes agree, at 4 they split. The right half is cheaper.
        job = dict(base=examples.load("thermal"),designs={"a":{}},scenarios={"on":{}},
                   meshes={"x":{},"y":{"links/0/2":1}}, ranges={"power_W/0":[0,8,9]},
                   metrics={"T":dict(unit="K",goal="min",max=305,path="fields/temperature_K/0")})
        with TemporaryDirectory() as root:
            path = Path(root)/"study.db"
            store.advance(path,source="synthetic",revision="v",interleave=True,budget=0,**job)
            times = [v for seconds in (1,1,9,9,1,1) for v in (0,seconds*10**9)]
            with patch.object(store,"perf_counter_ns",side_effect=times):
                store.refine(path,revision="v",budget=6,strategy="rate")
            result = store.refine(path,revision="v",budget=2,strategy="rate",min_gain=2)
            self.assertEqual(result["pending"]["level"],6)
            self.assertEqual(result["pending"]["gain_per_s"],1.5)
            self.assertEqual(result["completed"],6)
            store.resume(path,revision="v")
            self.assertEqual(store.report(path),study.frontier(**job))
