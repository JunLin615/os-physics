import unittest

import numpy as np

from benchmarks.base_probe_rotation import request
from os_physics.project import run


class Registration(unittest.TestCase):
    def test_bounded_rotation(self):
        for radius, low, high in [(0., 12., 21.), (1., 3., 11.), (2., -1., 1.)]:
            fit = run(request(radius), "base_history")["density_groups"]["pair"]["retained"]
            self.assertGreater(fit["minimum_peak_m"][0], low*1.e-9)
            self.assertLess(fit["minimum_peak_m"][1], high*1.e-9)
            if radius:
                self.assertEqual(fit["rotation_rad"], radius*.001)
                self.assertEqual(np.min(fit["rotation_delay_lower_m"]), fit["minimum_peak_m"][0])

    def test_interior_and_native_replay(self):
        data = request()
        group = data["density_groups"]["pair"]
        group["rotation_knots_rad"] = [-.004, .004]
        group["zero_radius_m"] = [1.e-9, 1.e-9]
        for p in data["relative_probes"].values():
            p.update(density_cap=1., density_subdivisions=1, truncation_bound=True)
        coarse = run(data, "base_history")["density_groups"]["pair"]["all_modes"]
        group["rotation_knots_rad"].insert(1, .002)
        fit = run(data, "base_history")["density_groups"]["pair"]["all_modes"]
        self.assertLessEqual(coarse["minimum_peak_m"][0], fit["minimum_peak_m"][1])
        self.assertGreater(coarse["minimum_peak_m"][1], fit["minimum_peak_m"][1])
        theta = fit["rotation_rad"]
        c, s = np.cos(theta), np.sin(theta)
        matrix = np.array([[c, -s], [s, c]])
        del data["density_groups"]
        observed = []
        for p, axis in zip(data["relative_probes"].values(), [[s, 0., c], [c, 0., -s]], strict=True):
            p["axis"] = axis
            observed.append(p.pop("observed_ends_m"))
            p["windows_s"] = (np.array(p["windows_s"])+fit["delay_s"]).tolist()
            for key in ("density_cap", "density_subdivisions", "free_density", "delay_knots_s",
                        "truncation_bound"):
                del p[key]
        native = run(data, "base_history")["relative_probes"]
        measured = []
        for p in native.values():
            values = np.asarray(p["candidates"][0]["sweep"]["controls_m"])
            measured.append(values[[0, -1], [0, -1]])
        residual = (np.asarray(measured)-observed).reshape(2, -1).T+fit["zero_shift_m"]
        np.testing.assert_allclose(residual @ matrix.T, np.array(fit["residuals_m"])[:, :, 0],
                                   rtol=0., atol=1.e-18)

    def test_incompatible_lags_and_memory(self):
        for update in ({"tau_s": .001}, {"initial_m": 1.e-6}):
            data = request()
            data["relative_probes"]["x"]["readout"].update(update)
            with self.assertRaisesRegex(ValueError, "rotation"):
                run(data, "base_history")
