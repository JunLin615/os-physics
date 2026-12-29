import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import run


class Calorimetry(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())

    def test_irregular(self):
        output = run(self.case,"calorimetry")
        # G = 1+t, rise = 2t. Integral t^2+2t^3/3.
        np.testing.assert_allclose(output["coolant_J"],[5/3,23/3])
        first = 4*(1-np.exp(-.75))
        self.assertAlmostEqual(output["predicted_minus_log_J"][0],6-2*first-5/3)

    def test_overlap(self):
        self.case.pop("model")
        self.case["times_s"] = [.2,.8,1.7]
        self.case["inlet"], self.case["outlet"] = self.case["outlet"], self.case["inlet"]
        t = np.array(self.case["times_s"])
        np.testing.assert_allclose(run(self.case,"calorimetry")["coolant_J"],-np.diff(t*t+2*t**3/3))

    def test_reject(self):
        self.case["outlet"]["max_gap_s"] = 1
        with self.assertRaisesRegex(ValueError,"max_gap"):
            run(self.case,"calorimetry")
        self.case["outlet"].pop("max_gap_s")
        self.case["times_s"] = [0,2.1]
        with self.assertRaisesRegex(ValueError,"coverage"):
            run(self.case,"calorimetry")
        self.case["times_s"] = [0,2]
        with self.assertRaisesRegex(ValueError,"identical"):
            run(self.case,"calorimetry")
