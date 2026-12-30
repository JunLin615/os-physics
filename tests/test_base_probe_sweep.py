from fractions import Fraction
from math import comb
import unittest

import numpy as np

from benchmarks.base_probe_sweep import request
from os_physics.base_probe_patch import patch_probe
from os_physics.project import run


def evaluate(path, t):
    knots = list(map(Fraction, path["cuts"]))
    i = next(i for i, end in enumerate(knots[1:]) if end >= t)
    x = float((t-knots[i])/(knots[i+1]-knots[i]))
    n = path["degree"]
    return np.array([comb(n, k)*x**k*(1-x)**(n-k) for k in range(n+1)]) @ path["weight_controls"][i]


class Sweep(unittest.TestCase):
    nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]
    faces = [[0, 1, 3], [0, 2, 3]]
    patch = [[0., .75, 0.], [.25, .75, 0.], [0., 1., 0.]]

    def test_folded_reading_interior(self):
        # Field |x-y|. The diagonal bisects the aperture at t=.5.
        graded = dict(u=[0., 1.], v=[0., 1.], values=[[0., 0.], [0., 4.]])
        for profile, mean in [(None, 1/12), (graded, 1/15)]:
            path = patch_probe(self.patch, 0., self.nodes, self.faces, response_uv=profile,
                               sweep_uv=[3, -3])["candidates"][0]["sweep"]
            self.assertEqual(path["cuts"], ["0", "1/3", "1/2", "2/3", "1"])
            for t, value in [(0, .75), (1, .75), (Fraction(1, 2), mean)]:
                self.assertAlmostEqual(evaluate(path, t) @ [0, 1, 1, 0], value)

    def test_profile_breaks_and_arbitrary_position(self):
        profile = dict(u=[0., .25, 1.], v=[0., .5, 1.], values=[[0, 1, 1], [3, 0, 1], [0, 0, 4]])
        path = patch_probe(self.patch, 0., self.nodes, self.faces, response_uv=profile,
                           sweep_uv=[3, -3])["candidates"][0]["sweep"]
        self.assertGreater(len(path["cuts"]), 5)
        for t in (Fraction(3, 8), Fraction(15, 32), Fraction(33, 64)):
            shifted = np.asarray(self.patch)+[.75*float(t), -.75*float(t), 0.]
            actual = patch_probe(shifted, 0., self.nodes, self.faces, response_uv=profile)["candidates"][0]
            self.assertEqual(actual["vertices"], path["vertices"])
            np.testing.assert_allclose(evaluate(path, t), actual["weights"], atol=2.e-16, rtol=0.)

    def test_native_windows_and_sweep_coverage(self):
        data = request(1, True)
        row = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
        path = row["sweep"]
        np.testing.assert_allclose(path["controls_m"][0][0], row["predicted_m"], atol=1.e-18, rtol=0.)
        probe = data["relative_probes"]["side"]
        probe["sweep_uv"] = [4., -3.]
        with self.assertRaises(ValueError):
            run(data, "base_history")
        with self.assertRaises(ValueError):
            patch_probe(self.patch, 0., self.nodes, self.faces+[self.faces[0]], sweep_uv=[3, -3])

    def test_shared_shift_and_tail_against_full_gate(self):
        data = request()
        probe = data["relative_probes"]["side"]
        probe.update(tail_correction=True, delay_knots_s=[-50.e-6, 0., 50.e-6])
        limited = run(dict(data, count=8), "base_history")
        full_interval = limited["relative_probes"]["side"]["candidates"][0]["sweep"]["envelope"]["all_modes"]
        del probe["delay_knots_s"], probe["tail_correction"]
        probe["windows_s"] = (np.asarray(probe["windows_s"])+11.e-6).tolist()
        direct = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]
        controls = np.asarray(direct["controls_m"])
        change = controls[-1, -1]-controls[0, 0]
        lo, hi = np.asarray(full_interval["endpoint_change_m"]).T
        self.assertTrue(np.all((lo <= change) & (change <= hi)))
        self.assertLess(hi[0], 0.)
        lo, hi = np.asarray(full_interval["range_m"]).T
        self.assertTrue(np.all((lo <= controls) & (controls <= hi)))

    def test_static_sweep_and_shared_initial_value(self):
        data = request()
        probe = data["relative_probes"]["side"]
        probe.update(truncation_bound=True, sweep_uv=[0., 0.])
        probe["readout"]["initial_m"] = .03
        direct = run(dict(data, count=8), "base_history")
        envelope = direct["relative_probes"]["side"]["candidates"][0]["sweep"]["envelope"]
        for key in ("retained", "all_modes"):
            np.testing.assert_array_equal(envelope[key]["endpoint_change_m"], np.zeros((3, 2)))

    def test_profile_and_time_with_one_table_at_both_ends(self):
        data = request(1, True)
        probe = data["relative_probes"]["side"]
        table = probe["response_uv"]
        table["lower"] = [[0., .1], [0., 1.]]
        table["values"] = [[1., .5], [.25, 2.]]
        table["upper"] = [[1., 1.], [1., 4.]]
        probe.update(delay_knots_s=[-50.e-6, 50.e-6])

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]

        result = read()["response_envelope"]["retained"]
        del probe["delay_knots_s"], table["lower"], table["upper"]
        table["values"] = [[.5, .9], [.1, 3.]]
        probe["windows_s"] = (np.asarray(probe["windows_s"])-21.e-6).tolist()
        sample = np.asarray(read()["controls_m"])
        lo, hi = np.asarray(result["range_m"]).T
        self.assertTrue(np.all((lo <= sample) & (sample <= hi)))
        delta = sample[-1, -1]-sample[0, 0]
        low, high = np.asarray(result["endpoint_change_m"]).T
        self.assertTrue(np.all((low <= delta) & (delta <= high)))
        self.assertLess(high[0]-low[0], hi[0]-lo[0])

    def test_profile_contrast_independent_on_one_face(self):
        from benchmarks.base_probe_calibration import calibrated

        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(sweep_uv=[.1, .1], truncation_bound=True)
        data["count"] = 2
        path = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]
        for key in ("retained", "all_modes"):
            np.testing.assert_allclose(path["response_envelope"][key]["endpoint_change_m"],
                                       path["envelope"][key]["endpoint_change_m"],
                                       atol=1.e-18, rtol=0.)

    def test_unknown_area_density_keeps_local_coordinates(self):
        step = [3., -3.]
        path = patch_probe(self.patch, 0., self.nodes, self.faces, sweep_uv=step,
                           free_density=True)["candidates"][0]["sweep"]
        density = path["density_controls"]
        absolute = np.array([0., 1., 1., 0.])
        # |x-y| is piecewise affine and fills [0,1] through translation.
        readings = np.asarray(density["weights"]) @ absolute
        np.testing.assert_allclose([readings.min(), readings.max()], [0., 1.])
        delta = np.asarray(density["differences"]) @ absolute
        local = np.asarray(density["local_uv"])
        np.testing.assert_allclose(delta, .5*(local[:, 0]-local[:, 1]))
        np.testing.assert_allclose([delta.min(), delta.max()], [-.5, .5])

    def test_zero_area_boundary_cannot_mix_opposite_sides(self):
        # Independent displacement jumps across a duplicated diagonal.
        path = patch_probe(self.nodes[:3], 0., self.nodes*2, [[0, 1, 3], [4, 6, 7]],
                           sweep_uv=[0., 0.], free_density=True)["candidates"][0]["sweep"]
        np.testing.assert_array_equal(path["density_controls"]["differences"], np.zeros((1, 6)))

    def test_supported_table_contained_in_free_density_range(self):
        data = request(1, True)
        probe = data["relative_probes"]["side"]
        probe["free_density"] = True
        table = probe["response_uv"]
        table.update(lower=[[0., 0.]]*2, upper=[[4., 4.]]*2)
        path = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]
        a, b = np.asarray(path["response_envelope"]["retained"]["endpoint_change_m"]).T
        c, d = np.asarray(path["density_envelope"]["retained"]["endpoint_change_m"]).T
        self.assertTrue(np.all((c < a) & (b < d)))
        del probe["sweep_uv"]
        with self.assertRaises(ValueError):
            run(data, "base_history")

    def test_marginal_compatibility_but_joint_exclusion(self):
        import json
        from pathlib import Path

        source = Path(__file__).resolve().parents[1]/"studies"/"base_density_fit.json"
        data = json.loads(source.read_text())
        probe = data["relative_probes"]["side"]

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]

        result = read()
        fit = result["density_fit"]["retained"]
        self.assertGreater(fit["minimum_peak_m"][0], 13.9e-9)
        self.assertLess(fit["minimum_peak_m"][1], 14.04e-9)
        mixture = fit["limiting_mixture"]
        self.assertAlmostEqual(sum(mixture["vertex_fractions"]), 1.)
        observed = np.array(probe.pop("observed_change_m"))
        delta = np.subtract(mixture["predicted_m"], observed)
        self.assertAlmostEqual(max(abs(delta))/fit["minimum_peak_m"][1], 1.)
        del probe["delay_knots_s"]
        low, high = np.array(read()["density_envelope"]["retained"]["endpoint_change_m"]).T
        self.assertTrue(np.all((low < observed) & (observed < high)))

    def test_density_calibration_tail_and_inputs(self):
        from benchmarks.base_probe_calibration import calibrated

        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(sweep_uv=[.1, .1], truncation_bound=True,
                     delay_knots_s=[-.001, .001], observed_change_m=[0., 0.])
        with self.assertRaises(ValueError):
            run(data, "base_history")
        probe["free_density"] = True
        path = run(dict(data, count=2), "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]
        self.assertEqual(path["density_fit"]["retained"]["minimum_peak_m"], [0., 0.])
        self.assertGreater(path["density_fit"]["all_modes"]["minimum_peak_m"][1], 0.)
        probe["observed_change_m"] = [0.]
        with self.assertRaises(ValueError):
            run(data, "base_history")
