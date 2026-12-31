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
