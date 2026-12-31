import tempfile
from pathlib import Path
import unittest

from os_physics import examples, frontier_store, study


class Metrics(unittest.TestCase):
    def test_history(self):
        job = dict(base=examples.load("mesh_contact"), designs=dict(base={}),
                   scenarios=dict(pulse={}), metrics=dict(
                       peak=dict(path="fields/response/steps/*/temperature_K/*", unit="K",
                                 goal="min", reduce="max"),
                       slide=dict(path="fields/response/steps/*/slip_J", unit="J",
                                  min=0, reduce="sum"),
                       angle=dict(path="fields/detector/exposures/*/reading_rad", unit="rad",
                                  goal="min", reduce="max_norm",
                                  require_true=["fields/detector/exposures/*/detected"])))
        row = study.frontier(**job)["designs"]["base"]["cases"]["pulse"]
        self.assertEqual(row["missing"], [])
        r = study.frontier(**job, select=["base", "pulse"])
        steps = r["fields"]["response"]["steps"]
        self.assertEqual(row["values"]["peak"], max(max(s["temperature_K"]) for s in steps))
        self.assertEqual(study.read(r, row["reductions"]["peak"]["path"]), row["values"]["peak"])
        self.assertAlmostEqual(row["values"]["slide"], sum(s["slip_J"] for s in steps))
        self.assertAlmostEqual(row["values"]["angle"], 97.82e-6, delta=1e-7)

    def test_archive(self):
        spec = dict(path="fields/temperature_K/*", unit="K", goal="min", reduce="max")
        job = dict(base=examples.load("thermal"), designs=dict(base={}),
                   scenarios=dict(on={}, warmer={"power_W/0":12}), metrics=dict(T=spec))
        with tempfile.TemporaryDirectory() as tmp:
            db = Path(tmp)/"study.db"
            frontier_store.advance(db, source="synthetic", revision="test", budget=1, **job)
            frontier_store.resume(db, revision="test")
            self.assertEqual(frontier_store.report(db), study.frontier(**job))
            frontier_store.screen(db, metrics=dict(T=dict(spec, max=310)))
            for edit in (dict(reduce="min"), dict(require_true=["fields/ready"])):
                with self.assertRaisesRegex(ValueError, "keep stored"):
                    frontier_store.screen(db, metrics=dict(T=dict(spec, **edit)))

    def test_ragged_and_missing(self):
        metrics = {k:dict(path="fields/*/v/*", reduce=k, unit="N", goal="min")
                   for k in ("max_abs","min","sum")}
        metrics["end"] = dict(path="fields/*/v/0", reduce="last", unit="N", max=5,
                              require_true=["fields/*/ok"])
        grid = study._Grid({}, dict(d={}), dict(s={}), metrics)
        rows = [dict(v=[-9,9], ok=True), dict(v=[3], ok=True)]
        def summary():
            return grid.summary(grid.point(0), {}, rows)
        self.assertEqual(summary()["values"], dict(max_abs=9, min=-9, sum=3, end=3))
        self.assertEqual(summary()["reductions"]["max_abs"]["sample"], -9)
        rows[0]["ok"] = False
        self.assertEqual(summary()["missing"], ["end"])
        for bad in ([], [None], [True], ["2"], {}):
            rows[0]["v"] = bad
            self.assertEqual(len(summary()["missing"]), 4)
            self.assertEqual(grid.report([summary()])["designs"]["d"]["status"], "unresolved")
        metrics["end"]["path"] = "fields/*/v/*"
        with self.assertRaisesRegex(ValueError, "exactly one"):
            study._Grid({}, dict(d={}), dict(s={}), metrics)
