import unittest

import numpy as np

from benchmarks.base_probe_channel_rotation import request
from benchmarks.base_probe_vector import request as vector
from os_physics.project import run


class AffineProbe(unittest.TestCase):
    def test_joint_three_coordinate_grid(self):
        data = request(-1000.)
        group = data["density_groups"]["pair"]
        group["rate_knots_ppm"] = [-1000., 1000.]
        result = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertEqual(result["rate_ppm"], -1000.)
        self.assertEqual(result["delay_s"], 0.)
        self.assertEqual(result["rotation_rad"], .002)
        self.assertLess(result["minimum_peak_m"][1], 1.e-17)
        self.assertEqual(np.shape(result["rate_rotation_delay_lower_m"]), (1, 2, 1))

    def test_interior_rate_and_filtered_tail(self):
        data = request(0.)
        group = data["density_groups"]["pair"]
        group["channel_rotation_knots_rad"] = [.002, .004]
        group["rate_knots_ppm"] = [-1000., 1000.]
        for probe in data["relative_probes"].values():
            probe["truncation_bound"] = True
        result = run(data, "base_history")["density_groups"]["pair"]["all_modes"]
        self.assertLess(result["minimum_peak_m"][0], 1.e-17)
        self.assertGreater(result["minimum_peak_m"][1], 1.e-9)

    def test_change_clock_and_input(self):
        data = vector(1.)
        group = data["density_groups"]["pair"]
        for probe in data["relative_probes"].values():
            probe.update(delay_knots_s=[0., 25.e-6], density_cap=1., density_subdivisions=1)
        group["rate_knots_ppm"] = [0., 250.]
        result = run(data, "base_history")["density_groups"]["pair"]["retained"]
        self.assertEqual(result["minimum_peak_m"][0], result["rate_delay_lower_m"][0][0])
        for knots in ([0., 0.], [-1.e6, 1.], [0., 2.e6]):
            group["rate_knots_ppm"] = knots
            with self.assertRaisesRegex(ValueError, "clock|history"):
                run(data, "base_history")
