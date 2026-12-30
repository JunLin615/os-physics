from fractions import Fraction
import unittest

import numpy as np

from benchmarks.base_probe_vector import request
from os_physics.project import run


class VectorDetector(unittest.TestCase):
    def test_joint_failure_despite_individual_trials(self):
        data = request(1.)
        result = run(data, "base_history")
        for row in result["relative_probes"].values():
            fit = row["candidates"][0]["sweep"]["bounded_density_fit"]["retained"]
            self.assertLess(fit["minimum_peak_m"][1], 15.e-9)
        fit = result["density_groups"]["pair"]["retained"]
        self.assertGreater(fit["minimum_peak_m"][0], 28.e-9)
        self.assertLess(fit["minimum_peak_m"][1], 38.e-9)
        self.assertLessEqual(np.linalg.norm(fit["centroid_offset_m"]), .001)
        self.assertEqual(sum(map(Fraction, fit["triangle_mass"])), 1)
        residuals = np.array(fit["residuals_m"])
        peak = np.linalg.norm(residuals[:, :, 0], axis=1).max()
        self.assertAlmostEqual(peak/fit["minimum_peak_m"][1], 1.)

    def test_uniform_three_axis_replay(self):
        data = request()
        probes = data["relative_probes"]
        probes["y"] = dict(probes["z"], axis=[0., 1., 0.],
                           readout=dict(tau_s=.001, initial_m=2.e-7))
        labels = ["z", "x", "y"]
        data["density_groups"]["pair"]["probes"] = labels
        for probe in probes.values():
            probe.update(density_cap=1., density_subdivisions=1,
                         delay_knots_s=[0., 25.e-6], truncation_bound=True)
        group = run(data, "base_history")["density_groups"]["pair"]
        self.assertEqual(group["retained"]["minimum_peak_m"], group["all_modes"]["minimum_peak_m"])
        target = group["retained"]
        del data["density_groups"]
        observations = []
        for name in labels:
            probe = probes[name]
            observations.append(probe.pop("observed_change_m"))
            del probe["delay_knots_s"], probe["density_cap"], probe["density_subdivisions"]
            del probe["truncation_bound"], probe["free_density"]
            probe["windows_s"] = (np.array(probe["windows_s"])+target["delay_s"]).tolist()
        results = run(data, "base_history")["relative_probes"]
        for j, name in enumerate(labels):
            controls = np.asarray(results[name]["candidates"][0]["sweep"]["controls_m"])
            actual = controls[-1, -1]-controls[0, 0]-observations[j]
            np.testing.assert_allclose(actual, np.array(target["residuals_m"])[:, j, 0],
                                       atol=1.e-18, rtol=0.)

    def test_invalid_group(self):
        for group in (None, {}, dict(probes=["z", "missing"]), dict(probes=["x"])):
            data = request()
            data["density_groups"]["pair"] = group
            with self.assertRaises(ValueError):
                run(data, "base_history")
        data = request()
        data["relative_probes"]["x"]["axis"] = [0., 0., 1.]
        with self.assertRaises(ValueError):
            run(data, "base_history")
