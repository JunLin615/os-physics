from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import inspect
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

from os_physics import capabilities, examples
from os_physics.__main__ import main
from os_physics.project import _methods


class InstalledExamples(unittest.TestCase):
    def test_coverage_and_inputs(self):
        root = Path(__file__).resolve().parents[1]
        catalog = examples.catalog()
        self.assertEqual({row["kind"] for row in catalog.values() if row["mode"] == "model"},
                         set(capabilities()))
        methods = _methods()
        for key, row in catalog.items():
            if row["mode"] == "analysis":
                case = examples.load(key)
                inspect.signature(methods[row["analysis"]]).bind(**case)
                self.assertEqual(case, json.loads((root/"studies"/(key.split("/")[1]+".json")).read_text()))
        with self.assertRaisesRegex(ValueError, "unknown example"):
            examples.load("../pyproject.toml")

    def test_edit_copy(self):
        case = examples.load("thermal")
        case["power_W"][0] = 0
        self.assertEqual(examples.solve("thermal")["temperature_K"], [306, 304, 300])

    def test_cli(self):
        for args, field in [(["--list-examples"], "analysis/import_solid"),
                            (["--example", "analysis/nodal_history"], "nodal_loads"),
                            (["--run-example", "workflow/assembly", "--fields",
                              "steps/surface/fields/cell_samples"], "steps/surface/fields/cell_samples")]:
            output = StringIO()
            with patch.object(sys, "argv", ["os-physics", *args]), redirect_stdout(output):
                self.assertIn(main(), (None, 0))
            self.assertIn(field, json.loads(output.getvalue()))
        with patch.object(sys, "argv", ["os-physics", "--run-example", "missing"]), redirect_stderr(StringIO()):
            self.assertEqual(main(), 2)

    def test_thermal_mechanical_replay(self):
        from os_physics import project
        for sample, path, unit in [
                ("line_cycle","steps/0/liquid_m3","m3"),
                ("partition_contact","history/1/interval/contact_J","J"),
                ("pulse_swept","steps/0/slip_J","J"),
                ("partition_history","totals/after_J","J"),
                ("follower_wear","history/0/cuts/shoe/removed_m3","m3"),
                ("hot_modes","states/0/frequency_Hz/0","Hz"),
                ("sealed_loop","steps/0/cooling/sealed/gas_Pa","Pa"),
                ("rebuild_p1","after_J","J")]:
            name = "analysis/"+sample
            row = project.record(examples.load(name),source="synthetic",revision="test",
                analysis=examples.catalog()[name]["analysis"],
                readings={path:dict(absolute=0,unit=unit)})
            self.assertTrue(project.replay(json.loads(json.dumps(row)))["within"])
