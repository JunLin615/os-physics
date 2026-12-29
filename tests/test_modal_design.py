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

    def test_independent_decay_primitive(self):
        from scipy.linalg import expm
        from os_physics.modal_design import _history
        windows = [[0., .01], [.015, .031]]
        hz = np.array([4., 5., 12.])
        zeta = .12
        values = _history(hz, windows, zeta)
        for i, (a, b) in enumerate(windows):
            for j, f in enumerate(hz):
                A = 2*np.pi*f*np.array([[0., 1.], [-1., -2*zeta]])
                average = np.linalg.solve(A, expm(A*b)-expm(A*a))/(b-a)
                np.testing.assert_allclose(values[i, j], average[0], atol=1.e-14)

    def test_phase_alias(self):
        period = 2*np.pi/np.sqrt(4000)
        self.data["ringdown"] = dict(windows_s=[[0, .001], [period, period+.001]], damping_ratio=0)
        self.assertEqual(run(self.data, "modal_design")["layouts"]["axes"]["rank"], 2)
        self.data["ringdown"]["windows_s"][1] = [period/4, period/4+.001]
        self.assertEqual(run(self.data, "modal_design")["layouts"]["axes"]["rank"], 4)

    def test_bad_time(self):
        for windows in ([], [[0, 0]], [[0, .01], [.009, .02]]):
            study = dict(self.data, ringdown=dict(windows_s=windows, damping_ratio=.01))
            with self.assertRaisesRegex(ValueError, "windows_s"):
                run(study, "modal_design")
