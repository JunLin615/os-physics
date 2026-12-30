import unittest

import numpy as np

from benchmarks.layer_levels import case
from os_physics import solve
from os_physics._thermal_extrema import _global_band, _thresholds


class FixedLevels(unittest.TestCase):
    def test_axial(self):
        model = case(2, 1, False)
        result = solve(model)["mechanics"]["stress_extrema"]
        self.assertNotIn("global_bands", result)
        self.assertNotIn("near_peak", result["cells"][0]["principal_min"])
        volume = result["thresholds"]["3.5"]["volume_inner_outer_m3"]
        np.testing.assert_allclose(volume, 1e-6, rtol=1e-11, atol=0)

    def test_closed_signed_levels(self):
        for sign, kind in ((1, "tension"), (-1, "compression")):
            records = []
            for i, level in enumerate((-1., 1e20)):
                field = np.zeros((4, 6))
                field[:, :3] = sign*level
                records.append((i, np.full(4, level), field, np.ones(1), kind))
            for t, expected in ((-1., 2), (0., 1), (np.nextafter(-1., 0.), 1),
                                (np.nextafter(-1., -2.), 2), (2e20, 0)):
                band = _global_band(records, 0, 3, threshold=t)
                self.assertEqual(band["volume_inner_outer_m3"], [expected]*2)

    def test_two_thresholds_and_peak(self):
        model = case(2, 1)
        r = solve(dict(model, peak_band_Pa=350000.))["mechanics"]["stress_extrema"]
        self.assertIn("global_bands", r)
        low, high = r["thresholds"]["14"]["volume_inner_outer_m3"]
        self.assertTrue(0 < low <= high < 4e-13)
        self.assertEqual(r["thresholds"]["16"]["candidates"], [])
        self.assertEqual(r["thresholds"]["16"]["volume_inner_outer_m3"], [0, 0])

    def test_bad_levels(self):
        model = case(2, 1)
        for bad in ({}, {"criterion": "mean", "at_least_Pa": 0},
                    {"criterion": "principal_max", "at_least_Pa": False},
                    {"criterion": "von_mises_max", "at_least_Pa": float("inf")}):
            with self.assertRaisesRegex(ValueError, "stress_thresholds"):
                list(_thresholds({"level": bad}))
            reason = "JSON compliant" if bad.get("at_least_Pa") == float("inf") else "stress_thresholds"
            with self.assertRaisesRegex(ValueError, reason):
                solve(dict(model, stress_thresholds={"level": bad}))
