import unittest
from unittest.mock import patch

from os_physics import examples
from os_physics.discovery import inspect_input


class Discovery(unittest.TestCase):
    def test_paths(self):
        case = examples.load("mesh_project")
        key = "layers/base/mesh/nodes_m"
        result = inspect_input(case, paths=[key, key+"/0", "materials/alloy"])
        self.assertEqual(result["inputs"][key]["size"], 8)
        self.assertEqual(result["inputs"][key+"/0"]["first"]["type"], "number")
        self.assertIn("E_Pa", result["inputs"]["materials/alloy"]["children"])
        del case["assignments"]
        with self.assertRaisesRegex(TypeError, "assignments"):
            inspect_input(case)

    def test_links(self):
        case = examples.load("workflow/assembly")
        with patch("os_physics.workflow.run") as run:
            report = inspect_input(case, workflow=True)
            run.assert_not_called()
        self.assertIn("steps/half/fields/temperature_K", report["steps"]["surface"]["deferred_sources"])
        case["steps"][-1]["bind"]["nodes_m"] = "steps/half/case/bad"
        with self.assertRaisesRegex(ValueError, "surface.*bad"):
            inspect_input(case, workflow=True)

    def test_extension_from_runtime(self):
        case = dict(source="test", steps=[
            dict(name="start", case=examples.load("thermal")),
            dict(name="next", analysis="facet_paths", case="steps/start/fields/job")])
        row = inspect_input(case, workflow=True)["steps"]["next"]
        self.assertTrue(row["deferred_signature"])
        self.assertIn("os_render", row["modules"])
