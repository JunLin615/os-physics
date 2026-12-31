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
