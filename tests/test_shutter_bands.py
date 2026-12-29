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

    def test_correlated_quadrature(self):
        spec = self.case["cross_spectrum"]
        spec["bands_Hz"] = [[90, 120]]
        row, delayed = solve(self.case)["bands"][0]["probes"]
        self.assertAlmostEqual(row["coherence_squared"], .64)
        self.assertAlmostEqual(row["phase_rad"], np.pi/2)
        self.assertAlmostEqual(row["correlation"], 0.)
        self.assertGreater(delayed["correlation"], .7)
        self.assertLess(delayed["coherence_squared"], .64)
        for pair in (row, delayed):
            x, y = pair["near_rms_m"], pair["far_rms_m"]
            np.testing.assert_allclose(pair["difference_rms_m"]**2,
                                       x*x+y*y-2*pair["cross_real_m2"])

    def test_cancellation_and_silent_channel(self):
        spec = self.case["cross_spectrum"]
        spec.update(bands_Hz=[[80, 125]], real_m2_Hz=[[[1, 0], [0, 0]]]*3,
                    imag_m2_Hz=[[[0]*2]*2]*3)
        for gain in (0., 1., -1., 1.-1.e-9):
            spec["inputs"][0]["transfer"] = [[f, 1, 0, gain, 0] for f in [80, 125]]
            row = solve(self.case)["bands"][0]["probes"][0]
            if gain == 0:
                for key in ("correlation", "coherence_squared", "phase_rad"):
                    self.assertIsNone(row[key])
            else:
                self.assertAlmostEqual(row["coherence_squared"], 1.)
                self.assertAlmostEqual(row["correlation"], np.sign(gain))
            np.testing.assert_allclose(row["difference_rms_m"]/row["near_rms_m"],
                                       1.-gain, rtol=2e-7)
