import unittest

import numpy as np

from benchmarks.base_probe_standards import request
from os_physics.project import run


class Standards(unittest.TestCase):
    def test_independent_interpolation(self):
        data = request(1.)
        group = run(data, "base_history")["density_groups"]["pair"]
        fit = group["retained"]
        self.assertLess(fit["minimum_peak_m"][1], 1.e-9)
        ref = np.array(fit["fitted_reference_m"])
        standards = data["density_groups"]["pair"].pop("standards")
        np.testing.assert_array_less(abs(ref-standards["reference_m"]), 1.000001e-9)
        for j, axis in enumerate(group["probes"]):
            x = data["relative_probes"][axis]["observed_ends_m"]
            y = np.interp(np.ravel(x), np.asarray(standards["indicated_m"])[:, j], ref[:, j])
            np.testing.assert_allclose(y, np.asarray(fit["calibrated_m"])[:, j], atol=1.e-18, rtol=0.)
        raw = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertGreater(raw["minimum_peak_m"][0], 310.e-9)

    def test_zero_drive_constant_report(self):
        data = request(10.)
        del data["acceleration_logs"]
        data["base_m_s2"] = [[0.]*3]*2
        for p in data["relative_probes"].values():
            p["observed_ends_m"] = [[2.e-7]*3]*2
        data["density_groups"]["pair"]["standards"]["reference_m"][1][0] = 100.e-9
        # Upper standard at z and exact midpoint of the two x standards.
        # Nearest admissible true readings are 90 and 0 nm.
        fit = run(data, "base_history")["density_groups"]["pair"]["retained"]
        np.testing.assert_allclose(fit["minimum_peak_m"], [90.e-9]*2, atol=1.e-12, rtol=0.)

    def test_invalid(self):
        for key, x in [("indicated_m", 1.e-6), ("radius_m", 61.e-6), ("radius_m", -1.)]:
            data = request(1.)
            data["density_groups"]["pair"]["standards"][key][0][0] = x
            with self.assertRaises(ValueError):
                run(data, "base_history")
