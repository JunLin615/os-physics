import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class RandomShutter(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/shutter_random.json").read_text())
        self.spec = self.case["cross_spectrum"]

    def test_independent_quadrature_sources(self):
        # Unit-power latent sources. Right is a delayed quadrature of the
        # shared source plus an independent component. Sum covariance using
        # cosine and sine responses, integrating by the harmonic primitive.
        self.spec["inputs"][1]["delay_s"] = .0007
        result = solve(self.case)
        expected = np.zeros((2, 2))
        windows = np.array(self.case["windows_s"])
        for f, df in zip([80, 100, 125], [10, 22.5, 12.5]):
            w = 2j*np.pi*f
            x, y = windows[:, ::2], windows[:, 1::2]
            gain = (np.exp(w*y)-np.exp(w*x))/(w*(y-x))
            for a, b in ((1, -.8j), (0, .6)):
                z = (gain[:, 0]*a - gain[:, 1]*b*np.exp(-w*.0007))*1e-8/.1
                expected += df*(np.outer(z.real, z.real)+np.outer(z.imag, z.imag))
        np.testing.assert_allclose(result["linear_covariance_rad2"], expected, rtol=1e-12, atol=0)
        np.testing.assert_allclose([row["linear_rms_rad"] for row in result["exposures"]],
                                   np.sqrt(expected.diagonal()), rtol=1e-12, atol=0)

    def test_common_mode_and_phase(self):
        self.spec["real_m2_Hz"] = np.full((3, 2, 2), 1e-16).tolist()
        self.spec["imag_m2_Hz"] = np.zeros((3, 2, 2)).tolist()
        same, shifted = solve(self.case)["exposures"]
        self.assertLess(same["linear_rms_rad"], 1e-20)
        self.assertGreater(shifted["linear_rms_rad"], 1e-7)
        self.spec["inputs"][1]["delay_s"] = .0025
        self.assertLess(solve(self.case)["exposures"][1]["linear_rms_rad"], 1e-20)

    def test_inconsistent_three_way_correlation(self):
        # Each pair is admissible but the whole matrix has a negative eigenvalue.
        self.spec["inputs"].append(dict(self.spec["inputs"][0], name="center"))
        self.spec["real_m2_Hz"] = [((1.8*np.eye(3)-.8)*1e-16).tolist()]*3
        self.spec["imag_m2_Hz"] = np.zeros((3, 3, 3)).tolist()
        with self.assertRaisesRegex(ValueError, "semidefinite"):
            solve(self.case)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "alone"):
            solve(dict(self.case, near={}))
        self.spec["imag_m2_Hz"][0][0][1] *= -1
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            solve(self.case)
        self.spec["inputs"][1]["name"] = "left"
        with self.assertRaisesRegex(ValueError, "unique"):
            solve(self.case)

    def test_refined_tabulation(self):
        self.spec["subdivisions"] = 4
        data = solve(self.case)
        self.assertEqual(data["cross_spectrum"]["frequencies_Hz"],
                         [80, 85, 90, 95, 100, 106.25, 112.5, 118.75, 125])
        self.assertEqual(data["quadrature"][-1]["linear_covariance_rad2"],
                         data["linear_covariance_rad2"])
