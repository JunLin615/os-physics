import unittest
from unittest.mock import patch

import numpy as np

from os_physics import examples, project, workflow


class Pose(unittest.TestCase):
    def test_pixel_lever_arm(self):
        case = examples.load("analysis/pupil_pose")
        case["rotation"] = [[0,-1,0],[1,0,0],[0,0,1]]
        row = workflow.solve(source="synthetic",steps=[
            dict(name="face",analysis="pupil_pose",case=case)])["steps"]["face"]["fields"]
        np.testing.assert_allclose(row["shift_m"],[.00200001,0,-.00199998])
        self.assertEqual(row["frame"]["u"],[0,0,-1])
        self.assertEqual(row["frame"]["v"],[0,1,0])
        case["rotation"][2][2] = -1
        with self.assertRaisesRegex(ValueError,"proper"):
            project.run(case,"pupil_pose")

    def test_missing_engine(self):
        self.assertIn("follow_pose",project.extensions()["thermal_relay"]["signature"])
        with patch("importlib.util.find_spec",return_value=None):
            with self.assertRaisesRegex(ValueError,"os_render"):
                project.run({},"thermal_relay")
