import unittest

import numpy as np

from os_physics import examples, solve


class SpotExposure(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("spot_monitor")

    def test_charge_weighting(self):
        self.case["spot"]["far"]["minimum_A"] = .0016
        self.case["snapshots"].reverse()
        result = solve(self.case)
        self.assertEqual(result["summary"]["missed_indices"], [1])
        matched, delayed = result["exposures"]
        self.assertAlmostEqual(matched["far"]["captured_J"], .007)
        self.assertAlmostEqual(matched["far"]["missed_J"], .001)
        self.assertAlmostEqual(matched["far"]["charge_C"], .0035)
        # 1.5 mC at -2/3 mm and 2 mC at 0 mm.
        np.testing.assert_allclose(matched["reading_rad"], [-np.arctan(1/350),0], atol=1e-15)
        # Triangle tail area is 1/8 s times the 1 mW deficit.
        self.assertAlmostEqual(delayed["far"]["missed_J"], .000125)
        self.assertAlmostEqual(delayed["far"]["shift_m"][0], -.002/31)

    def test_low_signal(self):
        self.case["spot"]["far"]["minimum_A"] = .0018
        matched, delayed = solve(self.case)["exposures"]
        self.assertIsNone(matched["reading_rad"])
        self.assertEqual(matched["far"]["status"], "weak")
        self.assertTrue(delayed["detected"])

    def test_full_miss(self):
        for snap in self.case["snapshots"][:3]:
            snap["structure"]["displacement_m"][3:] = [[0,.1,0]]*3
        matched, delayed = solve(self.case)["exposures"]
        self.assertEqual(matched["far"]["status"], "miss")
        self.assertIsNone(matched["far"]["uv_m"])
        self.assertIsNone(matched["reading_rad"])
        self.assertAlmostEqual(delayed["far"]["charge_C"], .00025)

    def test_dynamic_and_contact(self):
        for name,interval in [("workflow/vibration_monitor",[.001,.019]),
                              ("workflow/contact_monitor",[1,10])]:
            case = examples.solve(name)["steps"]["detector"]["case"]
            spot = dict(self.case["spot"], offsets_m=[[0,0]], power_W=[.004])
            pair = dict(near_s=interval, far_s=interval)
            window = solve(dict(case, spot=spot, exposures=[pair]))["exposures"][0]
            self.assertTrue(window["detected"])
            if "contact" in name:
                np.testing.assert_allclose(np.array(window["rigid_reading_rad"])
                                           + window["shape_contribution_rad"], window["reading_rad"])

    def test_bounds(self):
        for window in ([-1,1], [0,4], [2,2], [2,1]):
            self.case["exposures"][0]["near_s"] = window
            with self.assertRaisesRegex(ValueError, "interval"):
                solve(self.case)

    def test_incomplete_error(self):
        self.case["spot"]["far"]["minimum_A"] = .0018
        report = solve(self.case)["exposure_summary"]
        self.assertEqual(report["missed_indices"], [0])
        self.assertGreater(report["detected_peak_rad"], 0)
        self.assertIsNone(report["complete_peak_rad"])
        self.assertIsNone(report["margin_rad"])
        self.assertFalse(report["within"])

    def test_target(self):
        self.case["criteria"].update(target_rad=[.001, .002], limit_rad=.003)
        result = solve(self.case)
        report = result["exposure_summary"]
        self.assertEqual(report["outside_indices"], [0])
        peak = np.hypot(np.arctan(1/350)+.001, .002)
        self.assertAlmostEqual(report["complete_peak_rad"], peak)
        self.assertAlmostEqual(report["margin_rad"], .003-peak)
