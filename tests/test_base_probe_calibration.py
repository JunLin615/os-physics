from itertools import product
import unittest

import numpy as np

from benchmarks.base_probe_calibration import calibrated
from os_physics.base_probe_calibration import extrema
from os_physics.project import run


class Calibration(unittest.TestCase):
    def test_all_vertices_against_sorted_splits(self):
        rng = np.random.default_rng(112)
        for n in (2, 5, 7):
            x = rng.normal(size=n)
            lo = rng.random(n)
            hi = lo+rng.random(n)
            lo[::2] = hi[::2] = 0.
            values = [np.average(x, weights=w) for w in product(*zip(lo, hi, strict=True))]
            np.testing.assert_allclose(extrema(x, lo, hi), [min(values), max(values)], atol=1.e-14)

    def test_gates_and_sensitivity_masses(self):
        data = calibrated()
        result = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        basis = result["response_basis"]
        self.assertEqual([r["fraction"] for r in basis], [.0625]*2+[.25]*2+[.1875]*2)
        values = np.array([r["predicted_m"] for r in basis])
        intervals = np.array(result["response_range_m"])
        np.testing.assert_allclose(intervals, np.stack([values.min(0), values.max(0)], axis=1))
        self.assertTrue(np.all((intervals[:, 0] < result["predicted_m"]) &
                               (result["predicted_m"] < intervals[:, 1])))
        spec = data["relative_probes"]["side"]["response_uv"]
        spec["lower"] = spec["upper"] = spec["values"]
        fixed = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        for interval, nominal in zip(fixed["response_range_m"], result["predicted_m"], strict=True):
            np.testing.assert_allclose(interval, nominal, atol=1.e-18, rtol=0.)

    def test_invalid_bounds(self):
        for key, value in (("upper", [[0., .2]]*3), ("lower", [[1., 1.01]]*3),
                           ("lower", [[0., -.01]]*3), ("lower", [0., 1.])):
            data = calibrated()
            data["relative_probes"]["side"]["response_uv"][key] = value
            with self.assertRaises(ValueError):
                run(data, "base_history")

    def test_individually_attainable_but_not_together(self):
        from os_physics.base_probe_calibration import common_response

        basis = [dict(predicted_m=[x, x], fraction=.5) for x in [0., 2.e-9]]
        table = dict(lower=[[0., 0.]], upper=[[1., 1.]], values=[[.25, .75]])
        outcome = common_response(table, basis, [0., 2.e-9])
        self.assertTrue(outcome["lp_success"])
        np.testing.assert_allclose(outcome["minimum_peak_m"], [1.e-9]*2, rtol=1.e-12)
        table["lower"] = [[1., 0.]]
        table["values"] = [[1., .5]]
        bounded = common_response(table, basis, [2.e-9]*2)
        np.testing.assert_allclose(bounded["minimum_peak_m"], [1.e-9]*2, rtol=1.e-12)

    def test_native_replay_and_invalid(self):
        data = calibrated()
        spec = data["relative_probes"]["side"]
        spec["fit_response"] = True
        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        initial = read()
        fit = initial["response_fit"]
        lo, hi = fit["minimum_peak_m"]
        self.assertGreater(lo, 0.)
        self.assertLess(hi-lo, 1.e-15)
        self.assertLessEqual(hi, max(map(abs, initial["predicted_minus_log_m"])))
        spec["response_uv"]["values"] = fit["values"]
        spec["fit_response"] = False
        np.testing.assert_allclose(read()["predicted_m"], fit["predicted_m"], atol=1.e-18, rtol=0.)
        del spec["log"]
        spec["fit_response"] = True
        with self.assertRaises(ValueError):
            read()

    def test_truncated_profile_and_full_fit(self):
        data = calibrated()
        spec = data["relative_probes"]["side"]
        spec.update(fit_response=True, tail_correction=True)
        full = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        self.assertEqual(full["all_modes_response"]["fit"]["minimum_peak_m"],
                         full["response_fit"]["minimum_peak_m"])
        data["count"] = 2
        row = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        envelope = row["all_modes_response"]
        self.assertEqual(envelope["status"], "bounded")
        a, b = np.asarray(envelope["range_m"]).T
        c, d = np.asarray(full["response_range_m"]).T
        self.assertTrue(np.all((a <= c) & (b >= d)))
        low, high = envelope["fit"]["minimum_peak_m"]
        self.assertEqual(low, 0.)
        self.assertGreater(high, full["response_fit"]["minimum_peak_m"][1])

    def test_shared_signs_and_inconsistent_tail(self):
        from os_physics.base_probe_calibration import mode_intervals

        table = dict(values=[[1., 1.]], lower=[[0., 0.]], upper=[[1., 1.]])
        basis = [dict(fraction=.5, predicted_m=[x, x],
                      truncation=dict(bound_m=[.25, .25])) for x in (0., 2.)]
        result = mode_intervals(table, basis, [0., 2.])
        np.testing.assert_allclose(result["fit"]["minimum_peak_m"], [.75, 1.25])
        basis[0]["truncation"].update(correction_m=[.5, .5], remainder_m=[.1, .1])
        self.assertEqual(mode_intervals(table, basis)["status"], "inconsistent tail bounds")

    def test_one_clock_across_separate_gates(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(fit_response=True, delay_knots_s=[-.001, -.0005, 0., .0005, .001])
        probe["windows_s"].append([.03, .04])
        row = run(data, "base_history")["relative_probes"]["side"]
        outcome = row["candidates"][0]["delay_fit"]
        lo, hi = outcome["minimum_peak_m"]
        self.assertGreater(lo, .97e-6)
        self.assertLess(hi, 1.025e-6)
        self.assertEqual(outcome["delay_s"], -.001)
        # Keep measured log means fixed while shifting prediction gates.
        del probe["log"], probe["delay_knots_s"]
        probe["fit_response"] = False
        probe["windows_s"] = (np.array(probe["windows_s"])+outcome["delay_s"]).tolist()
        probe["response_uv"]["values"] = outcome["witness"]["values"]
        replay = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        actual = np.subtract(replay["predicted_m"], row["log"]["readings_m"])
        self.assertAlmostEqual(max(abs(actual))/hi, 1.)

    def test_shift_domain(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        for delays in ([0.], [0., 0.], [-.003, .001], [0., .08]):
            probe.update(fit_response=True, delay_knots_s=delays)
            with self.assertRaises(ValueError):
                run(data, "base_history")

    def test_joint_tail_and_continuous_delay(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(fit_response=True, delay_knots_s=[-.001, 0., .001], tail_correction=True)
        probe["windows_s"].append([.03, .04])

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        full = read()
        np.testing.assert_array_equal(full["delay_fit"]["minimum_peak_m"],
                                      full["all_modes_delay_fit"]["minimum_peak_m"])
        data["count"] = 2
        limited = read()
        outer = limited["all_modes_delay_fit"]
        self.assertGreater(limited["delay_fit"]["minimum_peak_m"][0], 40.e-6)
        self.assertLessEqual(outer["minimum_peak_m"][0], full["delay_fit"]["minimum_peak_m"][0])
        self.assertGreater(outer["minimum_peak_m"][1], full["delay_fit"]["minimum_peak_m"][1])
        del data["count"], probe["log"], probe["delay_knots_s"]
        probe.update(fit_response=False, tail_correction=False)
        probe["windows_s"] = (np.array(probe["windows_s"])+outer["delay_s"]).tolist()
        probe["response_uv"]["values"] = outer["witness"]["values"]
        actual = np.asarray(read()["predicted_m"])
        lo, hi = np.asarray(outer["witness"]["predicted_intervals_m"]).T
        self.assertTrue(np.all((lo <= actual) & (actual <= hi)))

    def test_delay_support_both_signs(self):
        from os_physics.base_probe_calibration import delayed_modes

        table = dict(values=[[1., 1.]], lower=[[0., 0.]], upper=[[1., 1.]])
        basis = [dict(fraction=.5, predicted_m=[[x, x], [x+1, x+1]],
                      truncation=dict(bound_m=[[.25, .25], [.25, .25]])) for x in (0., 2.)]
        result = delayed_modes(table, basis, [0., 2.], [0., 1.], np.full((2, 2), .8))
        np.testing.assert_allclose(result["minimum_peak_m"], [.65, 1.25])
