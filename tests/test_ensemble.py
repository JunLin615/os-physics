import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.project import record, replay, run


class Ensemble(unittest.TestCase):
    def setUp(self):
        self.model = json.loads(Path("examples/shutter_random.json").read_text())
        self.case = dict(source="synthetic baseline change", model=self.model,
                         parameters={"baseline_m": "m"},
                         readings={"exposures/0/linear_rms_rad": "rad"},
                         samples=[dict(probability=p, values={"baseline_m": x})
                                  for p, x in [(.25, .1), (.75, .2)]])

    def test_inverse_baseline(self):
        original = solve(self.model)
        cov = np.array(original["linear_covariance_rad2"])
        rms = np.sqrt(cov[0, 0])
        data = run(self.case, "ensemble")
        np.testing.assert_allclose(data["mean"], [.175, .625*rms])
        delta = [.1, -.5*rms]
        np.testing.assert_allclose(data["covariance"], .25*.75*np.outer(delta, delta))
        np.testing.assert_allclose(data["mixture_covariance_rad2"], (.25+.75/4)*cov)
        self.assertGreater(data["mixture_rms_rad"][0], data["mean"][1])
        self.assertEqual(self.model["baseline_m"], .1)
        project = record(self.case, source="test", revision="fixture", analysis="ensemble",
                         readings={"std/1": dict(absolute=1e-16, unit="rad")})
        self.assertTrue(replay(project)["within"])

    def test_joint_and_constant(self):
        self.case["parameters"]["windows_s/0/1"] = "s"
        for sample in self.case["samples"]:
            sample["values"]["windows_s/0/1"] = .002
        data = run(self.case, "ensemble")
        self.assertEqual(data["std"][1], 0.)
        self.assertEqual(data["covariance"][1], [0.]*3)

    def test_invalid(self):
        for p in (0, -1, .5, True):
            self.case["samples"][0]["probability"] = p
            with self.assertRaises(ValueError):
                run(self.case, "ensemble")
        self.case["samples"][0]["probability"] = .25
        self.case["samples"][1]["values"]["baseline_m"] = -1
        with self.assertRaisesRegex(ValueError, "sample 1"):
            run(self.case, "ensemble")
        self.case["samples"][1]["values"].clear()
        with self.assertRaisesRegex(ValueError, "every parameter"):
            run(self.case, "ensemble")
