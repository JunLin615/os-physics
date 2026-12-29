from unittest import TestCase
from os_physics.project import record,replay,loads


class Project(TestCase):
    def test_round_trip_and_drift(self):
        case = dict(kind="thermal",fixed_K={1:300},power_W=[4,0],links=[[0,1,2]])
        data = record(case,source="synthetic",revision="test",readings={
            "temperature_K/0": dict(unit="K",absolute=.1)})
        self.assertTrue(replay(data)["within"])
        case["power_W"][0] = 22
        self.assertTrue(replay(data)["within"])
        data["case"]["power_W"][0] = 8
        out = replay(data)
        self.assertFalse(out["within"])
        self.assertAlmostEqual(out["readings"]["temperature_K/0"]["difference"],2)

    def test_duplicate_and_nonfinite(self):
        for raw in ('{"links":[],"links":[1]}','{"temperature":1e999}'):
            with self.assertRaises(ValueError):
                loads(raw)

    def test_monitor_reading(self):
        from pathlib import Path
        root = Path(__file__).parents[1]
        case = loads((root/"examples/monitor_post.json").read_text())
        settings = loads((root/"studies/record.json").read_text())
        data = record(case,revision="test",**settings)
        self.assertTrue(replay(data)["within"])

    def test_study_replay(self):
        from pathlib import Path
        root = Path(__file__).parents[1]/"studies"
        case = loads((root/"support_noise.json").read_text())
        settings = loads((root/"record_identify.json").read_text())
        data = record(case, revision="test", **settings)
        self.assertEqual(data["format"], "os-physics/project-2")
        self.assertTrue(replay(data)["within"])
        data["fields"]["rank"] = 1
        self.assertFalse(replay(data)["within"])
        for name in (None, "missing"):
            with self.assertRaises(ValueError):
                replay(dict(data, analysis=name))
        with self.assertRaises(ValueError):
            replay(dict(data, format="os-physics/project-1"))

    def test_named_analyses(self):
        from pathlib import Path
        from os_physics.project import analyses, run
        root = Path(__file__).parents[1]/"studies"
        self.assertIn("subspaces", analyses()["correlate"])
        for name, path in [("correlate", "shear"), ("calibrate", "calibration"),
                           ("base_sweep", "base_sweep"), ("base_history", "base_pulse"),
                           ("quality", "quality"), ("identify", "support_noise")]:
            with self.subTest(name=name):
                self.assertTrue(run(loads((root/(path+".json")).read_text()), name))
        with self.assertRaisesRegex(ValueError, "unknown analysis"):
            run({}, "missing")
