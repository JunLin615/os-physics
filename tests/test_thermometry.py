import json
import unittest
import numpy as np

from benchmarks.thermometry import SAVED, instrument, fit_case
from os_physics import solve, identify


class Thermometry(unittest.TestCase):
    def setUp(self):
        self.packet = json.loads(SAVED.read_text().splitlines()[0])
        self.case = instrument(self.packet, 3)
        self.sensor = self.case["thermometers"]["corner"]

    def test_linear_response(self):
        # On each triangle E[N_i N_j] = (1 + delta_ij)/12.
        # Split the instrument along x=y and integrate shape*response.
        result = solve(self.case)
        sensor = result["thermometers"]["corner"]
        self.assertAlmostEqual(sensor["area_m2"]/1e-18, 32.)
        self.assertAlmostEqual(sensor["response_integral_m2"]/1e-18, 32*4/3)
        np.testing.assert_allclose(sensor["weights"], [.225, .1, .05, .625])
        np.testing.assert_allclose(sensor["centroid_m"], [4.5e-9, 3.5e-9, 3e-8])
        self.sensor["response"] = [0, 100, 300]
        self.assertAlmostEqual(solve(self.case)["thermometers"]["corner"]["temperature_K"],
                               sensor["temperature_K"])

    def test_history(self):
        self.case.update(times_s=[0, 1e-9, 2e-9], initial_K=[300]*16,
                         capacity_J_m3K=[2e6], power_scale=[1, 0])
        result = solve(self.case)
        expected = np.asarray(result["history_K"])[:, -4:] @ [.225, .1, .05, .625]
        np.testing.assert_allclose(result["thermometers"]["corner"]["history_K"], expected)

    def test_coverage(self):
        for changes, text in [(dict(response=[0, 0, 0]), "response"),
                              (dict(frame="other"), "frame"),
                              (dict(faces=self.sensor["faces"][:1]), "coverage")]:
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, text):
                solve(dict(self.case, thermometers={"corner": dict(self.sensor, **changes)}))

    def test_fit_bias(self):
        report = identify.solve(**fit_case(self.packet, 3))
        self.assertEqual(report["units"], ["W/(m K)"])
        self.assertLess(report["chi_square"], 1e-12)
        self.assertAlmostEqual(report["estimates"][0], 1.015069, places=5)
        self.assertLess(report["holdout"][0]["prediction_z"], -7)
