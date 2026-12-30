from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
from io import StringIO
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

from os_physics.__main__ import main
from os_physics.workflow import solve


CASE = Path(__file__).resolve().parents[1]/"studies/assembly_workflow.json"


class Workflow(unittest.TestCase):
    def test_end_to_end(self):
        data = json.loads(CASE.read_text())
        snapshot = deepcopy(data)
        out = solve(**data)["steps"]
        self.assertEqual(data, snapshot)
        self.assertEqual(out["full"]["case"]["absorption"]["total_W"], 1)
        for name, power in (("full", 1), ("half", .5)):
            fields = out[name]["fields"]
            self.assertAlmostEqual(fields["balance_W"], 0)
            self.assertAlmostEqual(fields["projection"]["mapped_W"], power)
            # Unit tetrahedron scaled by L, node 3 clamped at 300 K.
            # The z stiffness term between nodes 0 and 3 is kL/6.
            self.assertAlmostEqual(fields["temperature_K"][0], 300+6*power/(100*.001))
        face = out["surface"]["fields"]
        self.assertEqual(face["uncovered_indices"], [4])
        self.assertAlmostEqual(face["temperature_K"][3], 335.625)
        self.assertIn("pose", face)
        self.assertEqual(face["displacement_m"][1], out["half"]["fields"]["structure"]["displacement_m"][1])
        self.assertEqual(face["frame"], "bench")

    def test_analysis_and_index(self):
        case = dict(kind="thermal", power_W=[1, 0], fixed_K={"1": 300}, links=[[0, 1, 1]])
        steps = [dict(name="compare", analysis="variants",
                      case=dict(base=case, variants={"extra": {"power_W/0": 3}},
                                metrics={"end": "temperature_K/0"})),
                 dict(name="bath", case=case, bind={"fixed_K/1": "steps/compare/fields/rows/1/values/end"})]
        out = solve(source="synthetic", steps=steps)["steps"]
        self.assertEqual(out["bath"]["fields"]["temperature_K"], [304, 303])

    def test_bad_links(self):
        for bindings in ({"missing": "inputs/half"}, {"absorption": "steps/future/case"},
                         {"absorption/power_W/0": "inputs/half_W",
                          "absorption/power_W/00": "inputs/half_W"}):
            data = json.loads(CASE.read_text())
            data["steps"][1]["bind"] = bindings
            with self.assertRaisesRegex(ValueError, "workflow step half"):
                solve(**data)
        data = json.loads(CASE.read_text())
        data["steps"][2]["case"]["frame"] = "other"
        with self.assertRaisesRegex(ValueError, "surface.*mesh_frame"):
            solve(**data)
        with self.assertRaisesRegex(ValueError, "unique"):
            solve(source="synthetic", inputs=data["inputs"], steps=[data["steps"][0]]*2)

    def test_batch_keeps_other_results(self):
        stdout, stderr = StringIO(), StringIO()
        with patch.object(sys, "argv", ["os-physics", "--workflow", "-", str(CASE),
                                       "--fields", "steps/surface/fields/uncovered_indices"]), \
             patch.object(sys, "stdin", StringIO("{}")), redirect_stdout(stdout), redirect_stderr(stderr):
            self.assertEqual(main(), 2)
        self.assertEqual(json.loads(stderr.getvalue())["case"], "-")
        self.assertEqual(json.loads(stdout.getvalue()), {"steps/surface/fields/uncovered_indices": [4]})
