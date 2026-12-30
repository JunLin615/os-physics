import unittest

import numpy as np

from benchmarks.base_probe_end_logs import request
from benchmarks.base_probe_ends import request as direct
from os_physics.project import run


class PairedLogs(unittest.TestCase):
    def test_calibrated_logs_and_limited_zero(self):
        result = run(request(100.), "base_history")
        self.assertEqual(result["relative_probes"]["x"]["end_logs"]["start"]["samples"], 4)
        group = result["density_groups"]["pair"]
        for j, name in enumerate(group["probes"]):
            expected = direct(200.)["relative_probes"][name]["observed_ends_m"]
            np.testing.assert_allclose(np.array(group["observed_ends_m"])[:, :, j],
                                       expected, rtol=0., atol=1.e-18)
        fit = group["retained"]
        self.assertGreater(fit["minimum_peak_m"][0], 97.e-9)
        self.assertLess(fit["minimum_peak_m"][1], 100.e-9)
        self.assertLessEqual(abs(fit["zero_shift_m"][0]), 100*1.e-9)
        self.assertEqual(fit["zero_shift_m"][1], 0.)
        larger = run(request(200.), "base_history")["density_groups"]["pair"]["retained"]
        self.assertLess(larger["minimum_peak_m"][1], 1.e-9)

    def test_constant_zero_cannot_reverse(self):
        data = direct()
        data["density_groups"]["pair"]["zero_radius_m"] = [200.e-9, 0.]
        for row in data["relative_probes"]["z"]["observed_ends_m"]:
            row[0] += 200.e-9
            row[1] -= 200.e-9
        fit = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertGreater(fit["minimum_peak_m"][0], 100.e-9)

    def test_gaps_and_radii(self):
        data = request(0.)
        data["relative_probes"]["z"]["end_logs"]["end"]["max_gap_s"] = .020
        for bad in [data, request(-1.)]:
            with self.assertRaises(ValueError):
                run(bad, "base_history")
