import json
from pathlib import Path
import unittest

import numpy as np
from os_physics.project import run


class ModalDesign(unittest.TestCase):
    def setUp(self):
        case = json.loads(Path("studies/shear.json").read_text())
        channels = case["channels"]
        channels["xz"] = dict(channels["x"], direction=(np.array([1., 0, 1])/np.sqrt(2)).tolist())
        self.data = dict(model=case["model"], channels=channels, frame="bench", source="unit noise",
                         layouts=dict(one=["x"], axes=["x", "y"], tilted=["xz", "y"]),
                         target=[0, 1], tolerance_m=1.e-10, cluster_Hz=.1, rank_rtol=1.e-8,
                         noise_m2=dict(channels=list(channels), covariance=np.eye(4).tolist()))

    def test_shear_and_axial_leakage(self):
        layouts = run(self.data, "modal_design")["layouts"]
        self.assertEqual(layouts["one"]["nullity"], 1)
        self.assertIsNone(layouts["one"]["noise_rms_m_sqrt_kg"])
        # Each free translation has 20 kg generalized mass per unit tip amplitude.
        self.assertAlmostEqual(layouts["axes"]["noise_rms_m_sqrt_kg"], np.sqrt(40))
        self.assertAlmostEqual(layouts["axes"]["leakage_gain"], 0.)
        self.assertAlmostEqual(layouts["tilted"]["noise_rms_m_sqrt_kg"], np.sqrt(60))
        self.assertAlmostEqual(layouts["tilted"]["leakage_gain"], 1.)

    def test_units_and_order(self):
        baseline = run(self.data, "modal_design")["layouts"]["tilted"]
        self.data["noise_m2"]["covariance"] = (np.eye(4)*1.e-18).tolist()
        self.data["layouts"]["tilted"].reverse()
        trial = run(self.data, "modal_design")["layouts"]["tilted"]
        np.testing.assert_allclose(trial["worst_noise_std_m_sqrt_kg"],
                                   1.e-9*baseline["worst_noise_std_m_sqrt_kg"])
        self.assertAlmostEqual(trial["leakage_gain"], baseline["leakage_gain"])

    def test_bad_design(self):
        for change in (dict(layouts={"a": ["y", "y"]}), dict(target=[1]),
                       dict(target=[0, 0]), dict(frame="lab"), dict(rank_rtol=0)):
            with self.assertRaises(ValueError):
                run(dict(self.data, **change), "modal_design")
