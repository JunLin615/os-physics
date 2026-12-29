import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


class RandomModes(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/support_random.json").read_text())

    def test_full_basis(self):
        for count in (6, 5, 3):
            if count == 5:
                self.case["springs"][0]["dofs"] = [2, 8]
            if count == 3:
                del self.case["springs"]
            data = solve(dict(self.case, audit_modes=count))
            self.assertLess(max(data["audit"]["error_rms_rad"]), 1.e-16)
            self.assertLess(np.max(data["audit"]["observed_error_rms_m"]), 1.e-16)

    def test_against_harmonic_sources(self):
        self.case["springs"][0]["dofs"] = [2, 8]
        self.case["observe"] = [0, 1, 2, 3]
        del self.case["exposure"]
        self.case["audit_modes"] = 1
        data = solve(self.case)
        spec = self.case.pop("cross_spectrum")
        left, right = [np.asarray(a["pattern"]) for a in spec["inputs"]]
        variance = np.zeros((4, 3))
        for f, df in zip(spec["frequencies_Hz"], [1, 2, 2, 2, 1]):
            delayed = right*np.exp(-2j*np.pi*f*.003)
            for source in (left-.8j*delayed, .6*delayed):
                case = dict(self.case, drive_Hz=[f], prescribed_real_m=[source.real.tolist()],
                            prescribed_imag_m=[source.imag.tolist()])
                error = np.asarray(solve(case)["samples"][0]["audit"]["observed_error_m"])
                variance += 1e-14*df*error**2
        np.testing.assert_allclose(data["audit"]["observed_error_rms_m"], np.sqrt(variance),
                                   rtol=1e-9, atol=1e-19)

    def test_band_additivity(self):
        from benchmarks.modal_footprints import setup
        result = solve(setup(1, True, 2))
        audit = result["audit"]
        self.assertGreater(audit["error_rms_rad"][0], 0.)
        for band in audit["error_bands"]:
            parts = [band[k] for k in ("below_covariance_rad2", "linear_covariance_rad2",
                                       "above_covariance_rad2")]
            np.testing.assert_allclose(np.sum(parts, axis=0), audit["error_covariance_rad2"])
