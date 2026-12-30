import unittest

import numpy as np

from benchmarks.cube_pulse import case
from os_physics import solve


class GridModal(unittest.TestCase):
    def test_all_faces_against_network(self):
        rng = np.random.default_rng(47)
        grid = dict(shape=[3, 2, 1], spacing_m=[.5, .3, .2], k_W_mK=2.,
                    generation_W_m3=rng.normal(size=6).tolist())
        box = dict(low_m=[.13, .21, .05], high_m=[1.33, .48, .19],
                   frame="local", grid_modal=True)
        data = dict(kind="thermal", grid=grid, grid_probes=dict(a=box))
        for axis in "xyz":
            for side in "+-":
                grid["faces"] = {axis+side: dict(temperature_K=300.)}
                row = solve(data)["grid_probes"]["a"]
                self.assertAlmostEqual(row["temperature_K"], row["grid_modal"]["temperature_K"], places=10)
                pulse = dict(data, grid=dict(grid, capacity_J_m3K=4.), times_s=[0., .01, .2, .7], initial_K=[300.]*6,
                             integrator="exponential", extra_power_W=rng.normal(size=(3, 6)).tolist())
                row = solve(pulse)["grid_probes"]["a"]
                np.testing.assert_allclose(np.subtract(row["history_K"], 300.),
                                           row["grid_modal"]["history_rise_K"], atol=1.e-11, rtol=0.)

    def test_independent_gate(self):
        def probe(steps, method):
            data = case(steps, method, 1, .5e-9)
            data["grid_probes"]["sensor"].update(grid_modal=True, initial_indicated_K=300.001,
                                                windows_s=[[.75e-9, 1.25e-9]])
            return solve(data)["grid_probes"]["sensor"]

        a, b = probe(1, "backward_euler"), probe(4, "exponential")
        def mean(row):
            window = row["grid_modal"]["windows"][0]
            self.assertEqual(window["radius_K"], 0.)
            return window["mean_rise_K"]

        self.assertAlmostEqual(mean(a), mean(b), places=14)
        self.assertGreater(abs(mean(a)-(a["windows"][0]["mean_K"]-300)), 1.e-5)
        self.assertGreater(abs(mean(b)-b["series"]["windows"][0]["mean_rise_K"]), 1.e-5)

    def test_sampling_bias_and_memory(self):
        data = case(2, "backward_euler", 1, .5e-9)
        data["times_s"] = [0., .1e-9, 1.e-9, 1.25e-9, 2.e-9]
        box = data["grid_probes"]["sensor"]
        box.pop("modes_xyz")
        box.update(grid_modal=True, windows_s=[[.02e-9, .07e-9], [.75e-9, 1.31e-9]],
                   initial_indicated_K=301.)
        original = solve(data)["grid_probes"]["sensor"]
        box["sampling_audit"] = True
        result = solve(data)["grid_probes"]["sensor"]
        audit = result["grid_modal"].pop("sampling_audit")
        self.assertEqual(result, original)
        self.assertGreater(max(map(abs, audit["save_deviations_K"])), 1e-5)
        for row in audit["windows"]:
            self.assertLessEqual(abs(row["save_error_K"]), row["save_absolute_bound_K"]+1e-14)
            self.assertLess(abs(row["closure_K"]), 2e-13)
        box["initial_indicated_K"] = 1.e18
        large = solve(data)["grid_probes"]["sensor"]["grid_modal"]["sampling_audit"]
        for a, b in zip(audit["windows"], large["windows"]):
            self.assertEqual(a["total_error_K"], b["total_error_K"])
        data["integrator"] = "exponential"
        exact = solve(data)["grid_probes"]["sensor"]["grid_modal"]["sampling_audit"]
        for a, b in zip(audit["windows"], exact["windows"]):
            self.assertLess(b["save_absolute_bound_K"], 1.e-11)
            self.assertEqual(a["interpolation_error_K"], b["interpolation_error_K"])

    def test_require_audit_inputs(self):
        data = case(1, "exponential", 1, .5e-9)
        box = data["grid_probes"]["sensor"]
        box.update(sampling_audit=True, grid_modal=True)
        with self.assertRaisesRegex(ValueError, "sampling_audit"):
            solve(data)
        box.update(windows_s=[[0., 1e-9]], grid_modal=False)
        with self.assertRaisesRegex(ValueError, "sampling_audit"):
            solve(data)
        box.update(grid_modal=True, sampling_audit=1)
        with self.assertRaisesRegex(ValueError, "sampling_audit"):
            solve(data)
