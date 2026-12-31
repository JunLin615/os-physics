import sqlite3
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from os_physics import examples, frontier_store as store, project, study


class BatchSteps(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"study.db"
        self.job = dict(base=examples.load("analysis/thermal_loop"),analysis="thermal_loop",
                        designs={"small":{},"large":{"network/capacity_J_K/4":10}},
                        scenarios={"nominal":{}},
                        metrics={"T":dict(unit="K",goal="min",path="fields/temperature_K/0")})

    def start(self,**options):
        return store.advance(self.path,source="synthetic",revision="local",**self.job,**options)

    def test_split(self):
        state = self.start(interval_budget=1,interleave=True,capture={"history_K":2,"steps":1})
        self.assertEqual((state["completed"],state["time_s"]),(0,.25))
        with self.assertRaisesRegex(ValueError,"resume"):
            store.refine(self.path,revision="local",budget=2)
        state = store.resume(self.path,revision="local",interval_budget=5)
        self.assertEqual((state["completed"],state["pending_index"],state["intervals"]),(1,1,2))
        self.assertEqual(store.resume(self.path,revision="local")["completed"],2)
        self.assertEqual(store.report(self.path),study.frontier(**self.job))
        ref = project.run(self.job["base"],"thermal_loop")
        for name in ("history_K","steps"):
            self.assertEqual(store.slice_field(self.path,0,name)["rows"],ref[name])

    def test_damage(self):
        self.start(interval_budget=2,shard=[1,2])
        with sqlite3.connect(self.path) as db:
            db.execute("UPDATE loop_steps SET payload='{}' WHERE pos=1")
        db.close()
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            store.resume(self.path,revision="local")
        self.assertEqual(store.page(self.path)["completed"],0)

    def test_failure(self):
        self.job["base"]["network"]["times_s"] = [0,0,2]
        self.assertEqual(self.start(interval_budget=1)["completed"],2)
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_solid(self):
        case = examples.load("analysis/solid_loop")
        self.job.update(base=case,analysis="solid_loop",designs={"plate":{}})
        self.assertEqual(self.start(interval_budget=1,capture={"steps":1})["time_s"],.5)
        store.resume(self.path,revision="local")
        self.assertEqual(store.report(self.path),study.frontier(**self.job))
        self.assertEqual(store.slice_field(self.path,0,"steps")["rows"],
                         project.run(case,"solid_loop")["steps"])

    def test_adaptive_switches(self):
        case = examples.load("thermal-switches")
        self.job.update(base=case,analysis=None,designs={"a":{}},
                        ranges={"grid/k_W_mK":[.5,1.5,3]})
        fields = ["history_K","intervals","surface_exchange/x+/interval_end_K"]
        self.start(budget=0,interleave=True,capture=dict.fromkeys(fields,1))
        state = store.refine(self.path,revision="local",budget=3,strategy="rate",interval_budget=2)
        self.assertEqual((state["pending_index"],state["time_s"]),(1,2))
        state = store.refine(self.path,revision="local",budget=1)
        self.assertEqual(state["proposals"][0]["reason"],"resume")
        ref = project.run(case)
        for name in fields:
            self.assertEqual(store.slice_field(self.path,1,name)["rows"],study.read(ref,name))
        store.resume(self.path,revision="local")
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_resume_after_center(self):
        self.job["ranges"] = {"network/initial_K/4":[299,301,3]}
        self.start(budget=0,interleave=True)
        state = store.refine(self.path,revision="local",budget=2,strategy="star",interval_budget=1)
        self.assertEqual(state["pending_index"],1)
        store.resume(self.path,revision="local")
        self.assertEqual(store.report(self.path),study.frontier(**self.job))

    def test_contact_and_paths(self):
        case = examples.load("thermal-materials")
        self.job.update(base=case,analysis=None,designs={"a":{}})
        fields = ["grid/contacts","history_K","intervals"]
        self.start(interval_budget=1,capture=dict.fromkeys(fields,1))
        store.resume(self.path,revision="local",interval_budget=1)
        store.resume(self.path,revision="local")
        for name in fields:
            self.assertEqual(store.slice_field(self.path,0,name)["rows"],study.read(project.run(case),name))
