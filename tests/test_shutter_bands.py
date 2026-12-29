import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


class ShutterBands(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/shutter_random.json").read_text())

    def test_piecewise_linear_density(self):
        self.case["cross_spectrum"]["bands_Hz"] = [[90, 110], [80, 125], [83, 87]]
        result = solve(self.case)
        densities = np.array([x["linear_psd_rad2_Hz"] for x in result["exposures"]])
        for row, w in zip(result["bands"], [[2.5, 15.5, 2], [10, 22.5, 12.5], [3, 1]]):
            np.testing.assert_allclose(np.square(row["linear_rms_rad"]), densities[:, :len(w)] @ w)
            parts = [np.array(row[k]) for k in ("below_covariance_rad2", "linear_covariance_rad2",
                                                 "above_covariance_rad2")]
            np.testing.assert_allclose(sum(parts), result["linear_covariance_rad2"], rtol=1e-13)
            for x in parts:
                self.assertGreaterEqual(np.linalg.eigvalsh(x).min(), -1e-28)

    def test_invalid(self):
        for invalid in ([], [90, 92], [[100, 100]], [[80, 130]], [[79, 100]], [[90, None]]):
            self.case["cross_spectrum"]["bands_Hz"] = invalid
            with self.assertRaisesRegex(ValueError, "bands_Hz"):
                solve(self.case)

    def test_structural_spectrum(self):
        case = json.loads(Path("examples/support_random.json").read_text())
        case["cross_spectrum"].update(bands_Hz=[[8, 10], [10, 16]], subdivisions=2)
        result = solve(case)
        a, b = result["bands"]
        np.testing.assert_allclose(a["above_covariance_rad2"], b["linear_covariance_rad2"])
        np.testing.assert_allclose(a["linear_covariance_rad2"], b["below_covariance_rad2"])
        del case["exposure"]
        with self.assertRaisesRegex(ValueError, "requires exposure"):
            solve(case)
