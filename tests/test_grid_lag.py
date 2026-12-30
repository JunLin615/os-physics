import unittest

from mpmath import mp
import numpy as np

from benchmarks.cube_pulse import case
from os_physics import solve
from os_physics._grid_probes import _cascade


class Lag(unittest.TestCase):
    def test_filter_kernel(self):
        ctx = mp.clone()
        ctx.dps = 60
        for x, y in ((1., 1.), (.001, .0010000000001), (1e-12, 1e-12),
                     (1.e-8, 10.), (1., 1.e-9), (10., 2.)):
            gen = ctx.matrix([[-x, 0, x], [y, -y, 0], [0, 0, 0]])
            exact = ctx.expm(gen)
            weights = [float(exact[1, i]) for i in (1, 0, 2)]
            np.testing.assert_allclose(_cascade(x, y), weights, rtol=1e-12, atol=0)

    def test_aliasing(self):
        first = solve(case(1, "exponential", 2, .5e-9))["grid_probes"]["sensor"]
        fine = solve(case(4, "exponential", 2, .5e-9))["grid_probes"]["sensor"]
        self.assertLess(first["indicated_K"][1], 300.0022)
        self.assertGreater(fine["indicated_K"][4], 300.0024)
        for key in ("indicated_rise_K", "indicated_radius_K"):
            np.testing.assert_allclose(first["series"][key], fine["series"][key][::4],
                                       atol=1e-15, rtol=0.)
        self.assertAlmostEqual(first["series"]["indicated_rise_K"][1], .002414671385, places=11)

    def test_ramp(self):
        grid = dict(shape=[1]*3, spacing_m=[1.]*3, generation_W_m3=2.,
                    capacity_J_m3K=1., k_W_mK=1.)
        probe = dict(frame="local", low_m=[0.]*3, high_m=[1.]*3, lag_s=.5)
        data = dict(kind="thermal", grid=grid, initial_K=[300.], times_s=[0., 1.],
                    grid_probes=dict(test=probe))
        self.assertAlmostEqual(solve(data)["grid_probes"]["test"]["indicated_K"][1],
                               301.+np.exp(-2))
        for invalid in (0., -1., True, None):
            probe["lag_s"] = invalid
            with self.assertRaisesRegex(ValueError, "lag_s"):
                solve(data)

    def test_mean_weights(self):
        from os_physics._grid_probes import _cascade_mean
        ctx = mp.clone()
        ctx.dps = 70
        for x, y in ((1., 1.), (.001, .0010000000001), (1e-12, 1e-12),
                     (1.e-8, 10.), (1., 1.e-9), (10., 2.), (.099, .097)):
            gen = ctx.matrix([[-x, 0, x, 0], [y, -y, 0, 0],
                              [0, 0, 0, 0], [0, 1, 0, 0]])
            exact = ctx.expm(gen)
            weights = [float(exact[3, i]) for i in (1, 0, 2)]
            np.testing.assert_allclose(_cascade_mean(x, y), weights, rtol=2e-12, atol=0.)

    def test_memory_on_unequal_intervals(self):
        data = case(2, "exponential", 1, .5e-9)
        data["times_s"] = [0., .25e-9, 1e-9, 1.9e-9, 2e-9]
        probe = data["grid_probes"]["sensor"]
        baseline = solve(data)["grid_probes"]["sensor"]
        probe["initial_indicated_K"] = 301.
        warm = solve(data)["grid_probes"]["sensor"]
        u = np.array(data["times_s"])/probe["lag_s"]
        for a, b, key in ((baseline, warm, "interval_mean_K"),
                          (baseline["series"], warm["series"], "interval_mean_rise_K")):
            np.testing.assert_allclose(np.subtract(b[key], a[key]), -np.diff(np.exp(-u))/np.diff(u),
                                       rtol=0., atol=2e-13)
        coarse = solve(case(1, "exponential", 1, .5e-9))["grid_probes"]["sensor"]["series"]
        for k in ("interval_mean_rise_K", "interval_mean_radius_K"):
            joined = (np.diff(u)*baseline["series"][k]).reshape(2, 2).sum(axis=1)/2
            np.testing.assert_allclose(joined, coarse[k], rtol=1.e-12)
        for bad in (True, -1., np.inf, None):
            probe["initial_indicated_K"] = bad
            with self.assertRaises(ValueError):
                solve(data)

    def test_windows_cross_power_changes(self):
        data = case(1, "exponential", 1, .5e-9)
        box = data["grid_probes"]["sensor"]
        box.update(initial_indicated_K=300.001,
                   windows_s=[[.75e-9, 1.25e-9], [0., 1.e-9], [1.e-9, np.nextafter(1.e-9, 2.e-9).item()]])
        probe = solve(data)["grid_probes"]["sensor"]
        a = probe["series"]
        self.assertAlmostEqual(probe["windows"][1]["mean_K"], probe["interval_mean_K"][0])
        self.assertAlmostEqual(a["windows"][2]["mean_rise_K"], a["indicated_rise_K"][1], places=15)
        fine = case(4, "exponential", 1, .5e-9)
        fine["grid_probes"]["sensor"].update(initial_indicated_K=300.001)
        b = solve(fine)["grid_probes"]["sensor"]["series"]
        for key, field in (("mean_rise_K", "interval_mean_rise_K"), ("radius_K", "interval_mean_radius_K")):
            self.assertAlmostEqual(a["windows"][0][key], np.mean(b[field][3:5]), places=15)
            self.assertAlmostEqual(a["windows"][1][key], a[field][0], places=15)
        for bad in (None, [], [[0., 0.]], [[0., 3.e-9]], [[False, 1.e-9]]):
            box["windows_s"] = bad
            with self.assertRaisesRegex(ValueError, "windows_s"):
                solve(data)

    def test_extreme_time_constants(self):
        def response(lag):
            data = case(lag_s=lag)
            data["grid_probes"]["sensor"]["windows_s"] = [[.5e-9, 1.5e-9]]
            return solve(data)["grid_probes"]["sensor"]

        fast = response(1.e-320)
        self.assertEqual(fast["indicated_K"], fast["history_K"])
        row = fast["series"]
        np.testing.assert_allclose(row["indicated_rise_K"], row["history_rise_K"])
        self.assertAlmostEqual(row["windows"][0]["mean_rise_K"],
                               response(1.e-24)["series"]["windows"][0]["mean_rise_K"], places=14)
        slow = response(1.e308)["series"]
        self.assertGreater(slow["windows"][0]["radius_K"], 0.)
