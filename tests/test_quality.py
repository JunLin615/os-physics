import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.quality import compare


def fixture():
    return json.loads((Path(__file__).resolve().parents[1] / "studies/quality.json").read_text())


class SurfaceQuality(unittest.TestCase):
    def test_different_saddles(self):
        result = compare(**fixture())
        self.assertEqual(result["observation"]["kind"], "synthetic")
        np.testing.assert_allclose(result["pose_delta"]["translation_m"], [0, 0, 3e-6], atol=1e-15)
        np.testing.assert_allclose(result["raw_rms_m"], np.hypot(3e-6, 2e-7))
        np.testing.assert_allclose(result["sag_rms_m"], 2e-7)
        np.testing.assert_allclose(result["sag_pv_m"], 4e-7)
        # Only the saddle mode survives planar piston and two tilts.
        np.testing.assert_allclose(result["sag_difference_sigma_m"], [5e-8]*4)
        np.testing.assert_allclose(result["standardized_sag"], [4, -4, 4, -4])

    def test_rigid_change_of_pose(self):
        case = fixture()
        points = np.array(case["points_m"])
        predicted = np.array(case["prediction"]["displacement_m"])
        r = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
        t = np.array([.03, -.05, .02])
        observed = (points + predicted) @ r.T + t - points
        case["observation"]["displacement_m"] = observed[::-1]
        result = compare(**case)
        self.assertGreater(result["raw_rms_m"], .05)
        self.assertLess(result["residual_rms_m"], 1e-16)
        np.testing.assert_allclose(result["pose_delta"]["rotation"], r, atol=1e-14)
        np.testing.assert_allclose(result["pose_delta"]["translation_m"], t)

    def test_uncertainty_by_independent_perturbations(self):
        case = fixture()
        case["prediction"]["sigma_m"] = 0
        case["normals"] = [[.6, 0, .8], [0, 1, 0], [0, 0, 1], [.8, .6, 0]]
        obs = case["observation"]
        obs["sigma_m"] = [2e-8, 3e-8, 7e-8, 1e-8]
        obs["displacement_m"] = [[.001, 0, .002], [0, .002, 0], [.001, -.001, .003], [0, 0, 0]]
        expected = compare(**case)["sag_difference_sigma_m"]
        var = np.zeros(4)
        h = 1e-7
        for i, sigma in enumerate(obs["sigma_m"]):
            for k in range(3):
                row = obs["displacement_m"][i]
                saved = row[k]
                row[k] = saved + h
                plus = np.array(compare(**case)["sag_difference_m"])
                row[k] = saved - h
                minus = np.array(compare(**case)["sag_difference_m"])
                row[k] = saved
                var += (sigma*(plus-minus)/(2*h))**2
        np.testing.assert_allclose(expected, np.sqrt(var), rtol=1e-7, atol=0)

    def test_zero_uncertainty_and_bad_inputs(self):
        case = fixture()
        case["prediction"]["sigma_m"] = 0
        case["observation"]["sigma_m"] = 0
        self.assertEqual(compare(**case)["standardized_sag"], [None]*4)
        for change in (dict(kind="unknown"), dict(point_ids=["NW"]*4), dict(frame="camera"),
                       dict(point_ids=["NW", "SW", "SE"]), dict(source=""),
                       dict(uncertainty_source=" "), dict(sigma_m=-1)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                compare(**dict(case, observation=case["observation"] | change))
