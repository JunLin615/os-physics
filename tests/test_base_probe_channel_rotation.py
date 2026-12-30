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
