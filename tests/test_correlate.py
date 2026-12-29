import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.correlate import correlate


class CorrelationTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(__file__).resolve().parents[1]
        self.case = json.loads((self.root / "studies/correlation.json").read_text())

    def test_mac_and_bounds(self):
        r = correlate(**self.case)
        self.assertTrue(r["source"].startswith("synthetic"))
        self.assertTrue(r["model_source"].startswith("synthetic"))
        a, b = r["observations"].values()
        self.assertEqual(a["candidates"], [0])
        self.assertTrue(a["within_uncertainty"][0])
        self.assertGreater(a["mac"][0], .999)
        self.assertEqual(b["candidates"], [1])
        self.assertFalse(b["within_uncertainty"][1])
        self.case["model_error_Hz"] = 0
        self.case["observations"]["first"]["shape"] = {"middle": -3.4, "end": 10}
        rows = correlate(**self.case)["observations"]
        self.assertEqual(rows["second"]["status"], "unmatched")
        np.testing.assert_allclose(rows["first"]["mac"], a["mac"])

    def test_competing(self):
        obs = self.case["observations"]
        obs["copy"] = obs["first"]
        rows = correlate(**self.case)["observations"]
        self.assertEqual(rows["first"]["status"], "ambiguous")
        self.assertEqual(rows["copy"]["status"], "ambiguous")
        self.assertEqual(rows["second"]["status"], "unique_candidate")
        self.case.update(min_mac=.1, model_error_Hz=100)
        self.assertEqual(correlate(**self.case)["observations"]["first"]["candidates"], [0, 1])

    def test_repeated_pair(self):
        model = json.loads((self.root / "examples/solid_modes.json").read_text())
        channels = dict(x=dict(node=3, point_m=[0, 0, 1], direction=[1, 0, 0]),
                        y=dict(node=3, point_m=[0, 0, 1], direction=[0, 1, 0]))
        # Two repeated shear modes. Their arbitrary eigenbasis may rotate.
        obs = dict(shear=dict(frequency_Hz=10, uncertainty_Hz=.1, shape=dict(x=1, y=0)))
        self.case.update(model=model, channels=channels, observations=obs, min_mac=.4)
        row = correlate(**self.case)["observations"]["shear"]
        self.assertEqual(row["status"], "ambiguous")
        self.assertAlmostEqual(sum(row["mac"][:2]), 1)
        self.assertIsNone(row["mac"][2])

    def test_bad_inputs(self):
        for edit in (dict(frame="other"), dict(source=""), dict(min_mac=1.1)):
            with self.assertRaises(ValueError):
                correlate(**dict(self.case, **edit))
        self.case["channels"]["end"]["node"] = 1
        with self.assertRaisesRegex(ValueError, "position"):
            correlate(**self.case)

    def test_shear_plane_and_blind_axis(self):
        case = json.loads((self.root / "studies/shear.json").read_text())
        groups = correlate(**case)["subspaces"]
        expected = [0, np.arctan(.02 / np.sqrt(2))]
        np.testing.assert_allclose(groups["all"]["principal_rad"], expected, atol=1e-14)
        self.assertEqual(groups["blind"]["status"], "saturated")
        self.assertAlmostEqual(groups["blind"]["holdout_error"]["a"]["z"], -.02)
        # Same plane, nonorthogonal recombination and sign change.
        case["observations"]["a"]["shape"] = dict(x=-4, y=0, z=-.04)
        groups = correlate(**case)["subspaces"]
        np.testing.assert_allclose(groups["all"]["principal_rad"], expected, atol=1e-14)
        self.assertAlmostEqual(groups["blind"]["holdout_error"]["a"]["z"], .01)

    def test_unobservable_or_truncated(self):
        case = json.loads((self.root / "studies/shear.json").read_text())
        case["subspaces"]["blind"]["holdout"] = ["x"]
        g = correlate(**case)["subspaces"]["blind"]
        self.assertEqual(g["predicted_rank"], 1)
        self.assertIsNone(g["principal_rad"])
        self.assertIsNone(g["holdout_error"])
        case["subspaces"]["all"].update(predicted=[0], observed=["a"])
        with self.assertRaisesRegex(ValueError, "whole predicted cluster"):
            correlate(**case)

    def test_quadratic_taps(self):
        from benchmarks.modal_array import study
        data = study()
        groups = correlate(**data)["subspaces"]
        self.assertEqual(groups["center"]["status"], "rank_deficient")
        edge = groups["edge"]
        self.assertEqual(edge["training_channels"], ["y", "z", "right"])
        np.testing.assert_allclose(edge["holdout_transfer"], [[0, 2, -1]], atol=5e-5)
        self.assertAlmostEqual(edge["holdout_noise_gain"]["left"], np.sqrt(5), places=4)
        self.assertEqual(groups["all"]["status"], "resolved")
        taps = data["channels"]["y"]["taps"]
        taps[1]["point_m"][0] += .1
        with self.assertRaisesRegex(ValueError, "position"):
            correlate(**data)
        taps[0]["weight"] = -.1
        with self.assertRaisesRegex(ValueError, "weights"):
            correlate(**data)

    def test_quadratic_single_node(self):
        case = json.loads((self.root / "studies/shear.json").read_text())
        case.pop("subspaces")
        case["model"]["order"] = 2
        case["channels"]["z"].update(node=6, point_m=[0, 0, .5])
        self.assertEqual(correlate(**case)["offset_m"]["z"], 0.)

    def test_noise_weighted_repeated_channel(self):
        data = json.loads((self.root / "studies/shear.json").read_text())
        data["channels"].update(x2=data["channels"]["x"], check=data["channels"]["x"])
        for row in data["observations"].values():
            row["shape"].update(x2=row["shape"]["x"], check=row["shape"]["x"])
        group = data["subspaces"]["blind"]
        group["holdout"] = ["check"]
        # x2 has four times the noise power of x. The held reading shares
        # covariance 0.5 with x in the original amplitude units.
        cov = np.diag([2., 4., 1., 1., 1.])
        cov[0, 4] = cov[4, 0] = .5
        group["channel_noise"] = dict(channels=["check", "x2", "z", "y", "x"], covariance=cov.tolist())
        result = correlate(**data)["subspaces"]["blind"]
        np.testing.assert_allclose(result["holdout_transfer"], [[.8, 0, 0, .2]], atol=1e-14)
        # Var(prediction - check) = 0.8 + 2 - 2 * 0.8 * 0.5 = 2.
        np.testing.assert_allclose(result["holdout_error_covariance"], [[2.]])
        self.assertAlmostEqual(result["holdout_error_std"]["check"], np.sqrt(2))

    def test_noise_validation(self):
        data = json.loads((self.root / "studies/shear.json").read_text())
        group = data["subspaces"]["blind"]
        for matrix in (np.ones((3, 3)), np.ones((2, 2)), np.diag([1., 1., -1.]),
                       np.array([[1., 0., 2.], [0., 1., 0.], [2., 0., 1.]])):
            group["channel_noise"] = dict(channels=["x", "y", "z"], covariance=matrix.tolist())
            with self.assertRaises(ValueError):
                correlate(**data)
