import unittest


from benchmarks.base_probe_channel_rotation import request
from os_physics.project import run


class ChannelRotation(unittest.TestCase):
    def test_different_filters(self):
        data = request()
        group = data["density_groups"]["pair"]
        for p in data["relative_probes"].values():
            p["truncation_bound"] = True
        result = run(data, "base_history")["density_groups"]["pair"]
        for key in ("retained", "all_modes"):
            item = result[key]
            self.assertEqual(item["residual_frame"], "channels")
            self.assertEqual(item["rotation_rad"], .002)
            self.assertLess(item["minimum_peak_m"][1], 1.e-17)
        group["channel_rotation_knots_rad"] = [-.004, .004]
        coarse = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertGreater(coarse["minimum_peak_m"][1], 1.e-8)
        self.assertLess(coarse["minimum_peak_m"][0], 1.e-17)

    def test_multiple_models(self):
        data = request()
        data["density_groups"]["pair"]["rotation_knots_rad"] = [-.1, .1]
        with self.assertRaisesRegex(ValueError, "one rotation"):
            run(data, "base_history")

    def test_channel_memory_does_not_rotate(self):
        for rate in (None, -1000.):
            data = request(rate, memory=True)
            group = data["density_groups"]["pair"]
            group["channel_rotation_knots_rad"] = [.002, .004]
            if rate is not None:
                group["rate_knots_ppm"] = [-1000., 0.]
            result = run(data, "base_history")["density_groups"]["pair"]["retained"]
            self.assertLess(result["minimum_peak_m"][1], 1.e-17)
            self.assertEqual(result["rotation_rad"], .002)
            self.assertEqual(result.get("rate_ppm"), rate)
            if rate is None:
                for probe in data["relative_probes"].values():
                    probe["readout"]["initial_m"] = 0.
                cold = run(data, "base_history")["density_groups"]["pair"]["retained"]
                self.assertGreater(cold["minimum_peak_m"][0], 1.e-6)
