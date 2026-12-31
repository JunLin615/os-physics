import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics import examples, field_store, solve, thermal


class ThermalJournal(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"fields"
        self.options = dict(source="synthetic",revision="test",frame="local")

    def test_switched_grid(self):
        job = examples.load("thermal-switches")
        direct = solve(job)
        result = thermal.stream(self.path,job,**self.options)
        self.assertNotIn("history_K",result)
        self.assertEqual(result["journal_steps"],len(direct["times_s"]))
        self.assertEqual(result["temperature_K"],direct["temperature_K"])
        for i,t in enumerate(direct["times_s"]):
            folder = self.path/f"step-{i:09d}"
            row = json.loads((folder/"row.json").read_text())
            self.assertEqual(row["time_s"],t)
            self.assertEqual(field_store.array(folder,"temperature_K").tolist(),direct["history_K"][i])
            if i:
                self.assertEqual(row["interval"],direct["intervals"][i-1])
                self.assertNotIn("paths",result["intervals"][i-1])
                for name,face in direct["surface_exchange"].items():
                    self.assertEqual(row["face_K"][name],face["interval_end_K"][i-1])

    def test_committed_prefix(self):
        job = dict(kind="thermal",times_s=[0,1,2],capacity_J_K=[2],initial_K=[300],power_W=[6])
        append = field_store.Journal.append
        def interrupt(journal,row):
            if row["time_s"] == 2:
                raise InterruptedError
            return append(journal,row)
        with patch.object(field_store.Journal,"append",interrupt),self.assertRaises(InterruptedError):
            thermal.stream(self.path,job,**self.options)
        self.assertEqual(field_store.array(self.path/"step-000000001","temperature_K").tolist(),[303])
        self.assertFalse((self.path/"step-000000002").exists())

    def test_resume_switch_clock(self):
        case = examples.load("thermal-switches")
        full = thermal.stream(self.path.parent/"full",case,**self.options)
        def advance(**kw):
            return thermal.stream(self.path,case,**self.options,**kw)
        self.assertFalse(advance(budget=0)["complete"])
        self.assertEqual(advance(resume=True,budget=2)["advanced"],2)
        done = advance(resume=True)
        self.assertEqual(done["advanced"],full["advanced"]-2)
        for k in ("switches","intervals","temperature_K","iterations","residual_W"):
            self.assertEqual(done[k],full[k])
        for i in range(done["journal_steps"]):
            name = f"step-{i:09d}/row.json"
            self.assertEqual((self.path/name).read_bytes(),(self.path.parent/"full"/name).read_bytes())
        self.assertEqual(advance(resume=True)["advanced"],0)
        with self.assertRaisesRegex(ValueError,"provenance"):
            thermal.stream(self.path,case,resume=True,**dict(self.options,revision="wrong"))
        with (self.path/"step-000000001/field-0.npy").open("ab") as f:
            f.write(b"x")
        with self.assertRaisesRegex(ValueError,"checksum"):
            advance(resume=True)

    def test_resume_exponential(self):
        case = dict(times_s=[0,1,3,4],capacity_J_K=[2],initial_K=[300],
                    power_W=[6],extra_power_W=[[0],[1],[2]],integrator="exponential")
        thermal.stream(self.path,case,budget=1,**self.options)
        done = thermal.stream(self.path,case,resume=True,**self.options)
        self.assertEqual(done["temperature_K"],[314])
        self.assertEqual(done["factorizations"],1)

    def test_circuit_restart(self):
        from os_physics import lens_cooling as loop, project
        case = examples.load("analysis/thermal_loop")
        for b in case["cooling"]["branches"]:
            b["inertance_Pa_s2_m3"] = 1e10
        reference = project.run(case,"thermal_loop")
        def run(**options):
            return loop.stream_loop(self.path,case,**dict(self.options,frame=case["frame"]),**options)
        self.assertEqual(run(time_budget_s=0)["journal_steps"],1)
        first = run(resume=True,budget=1)
        self.assertEqual(first["times_s"],[0.,.25])
        with patch.object(loop,"solve",wraps=loop.solve) as calls:
            result = run(resume=True)
            self.assertEqual(calls.call_count,3)
            self.assertEqual(run(resume=True)["advanced"],0)
            self.assertEqual(calls.call_count,3)
        self.assertEqual(result["totals"],reference["totals"])
        self.assertEqual(result["temperature_K"],reference["temperature_K"])
        for i,step in enumerate(reference["steps"],1):
            row = json.loads((self.path/f"step-{i:09d}"/"row.json").read_text())
            self.assertEqual(row["step"],step)

    def test_time_limit(self):
        job = examples.load("thermal-switches")
        with patch("os_physics.frontier_store.monotonic",side_effect=[0,0,2,3]):
            r = thermal.stream(self.path,job,time_budget_s=1,**self.options)
        self.assertEqual((r["advanced"],r["overrun_s"]),(1,2))
        self.assertFalse(r["complete"])
