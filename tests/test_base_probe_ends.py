import unittest

import numpy as np

from benchmarks.base_probe_ends import request
from os_physics.project import run


class AbsoluteDetector(unittest.TestCase):
    def test_bias_invisible_in_differences(self):
        a, b = (run(request(offset), "base_history") for offset in [0., 200.])
        self.assertLess(a["density_groups"]["pair"]["retained"]["minimum_peak_m"][1], 1.e-9)
        self.assertGreater(b["density_groups"]["pair"]["retained"]["minimum_peak_m"][0], 196.e-9)
        for row in b["relative_probes"].values():
            fit = row["candidates"][0]["sweep"]["bounded_density_fit"]["retained"]
            self.assertLess(fit["minimum_peak_m"][1], 1.e-9)

    def test_replay_with_memory_and_no_motion_of_patch(self):
        data = request()
        for p in data["relative_probes"].values():
            p.update(density_cap=1., density_subdivisions=1, sweep_uv=[0., 0.],
                     delay_knots_s=[0., 20.e-6], truncation_bound=True)
        data["relative_probes"]["z"]["readout"]["initial_m"] = 3.e-6
        group = run(data, "base_history")["density_groups"]["pair"]
        fit = group["retained"]
        self.assertEqual(fit["minimum_peak_m"], group["all_modes"]["minimum_peak_m"])
        del data["density_groups"]
        for p in data["relative_probes"].values():
            p["windows_s"] = (np.array(p["windows_s"])+fit["delay_s"]).tolist()
            for key in ("sweep_uv", "free_density", "density_cap", "density_subdivisions",
                        "observed_ends_m", "delay_knots_s", "truncation_bound"):
                del p[key]
        rows = run(data, "base_history")["relative_probes"]
        predicted = np.stack([rows[k]["candidates"][0]["predicted_m"] for k in group["probes"]], -1)
        expected = predicted-group["observed_ends_m"]
        np.testing.assert_allclose(np.array(fit["residuals_m"])[:, :, 0], expected.reshape(-1, 2),
                                   atol=1.e-18, rtol=0.)

    def test_invalid(self):
        for change in (dict(observed_ends_m=[[1]]), dict(observed_change_m=[1, 1, 1])):
            data = request()
            data["relative_probes"]["z"].update(change)
            with self.assertRaises(ValueError):
                run(data, "base_history")
