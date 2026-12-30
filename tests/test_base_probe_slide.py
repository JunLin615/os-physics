import unittest

import numpy as np

from benchmarks.base_probe_calibration import calibrated
from os_physics.base_probe_patch import patch_probe
from os_physics.project import run


class Slide(unittest.TestCase):
    def test_interior_minimum_and_replay(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        table = probe["response_uv"]
        table["lower"] = table["upper"] = table["values"]
        probe.update(slide_uv=[0., -.2], fit_response=True)

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        row = read()
        fit = row["slide"]["fit"]
        self.assertAlmostEqual(fit["slide_fraction"], .15930186704)
        np.testing.assert_allclose(fit["minimum_peak_m"], [.308523478e-6]*2)
        self.assertGreater(row["response_fit"]["minimum_peak_m"][0], 1.6e-6)
        del probe["slide_uv"]
        probe["patch_m"] = (np.asarray(probe["patch_m"])-[0, 0, .08*fit["slide_fraction"]]).tolist()
        np.testing.assert_allclose(read()["predicted_m"], fit["predicted_m"], atol=1.e-18, rtol=0.)

    def test_diagonal_slide_ignores_response_profile(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(slide_uv=[.3, -.1], fit_response=True)
        probe["response_uv"]["values"] = [[0., 2.], [1., 0.], [2., 1.]]

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        row = read()
        del probe["slide_uv"]
        probe["patch_m"] = (np.asarray(probe["patch_m"])+[.06, 0, -.04]).tolist()
        actual = read()
        for a, b in zip(row["response_basis"], actual["response_basis"], strict=True):
            np.testing.assert_allclose(np.subtract(b["predicted_m"], a["predicted_m"]),
                                       row["slide"]["change_m"], atol=1.e-18, rtol=0.)

    def test_coverage_interior_and_endpoint(self):
        nodes = [[0., 0., 0.], [8., 0., 0.], [0., 8., 0.],
                 [2., 0., 0.], [3., 0., 0.], [2., 1., 0.]]
        square = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]
        with self.assertRaises(ValueError):
            patch_probe(square, 0., nodes, [[0, 1, 2], [3, 4, 5]], slide_uv=[4, 0])
        with self.assertRaises(ValueError):
            patch_probe(square, 0., nodes, [[0, 1, 2]], slide_uv=[4, np.nextafter(2., 3.)])
        fit = patch_probe(square, 0., nodes, [[1, 0, 2]], slide_uv=[4, 2])
        slide = fit["candidates"][0]["slide"]
        self.assertEqual(dict(zip(slide["vertices"], slide["weight_change"], strict=True)),
                         {0: -.75, 1: .5, 2: .25})

    def test_common_time_and_position_replay(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        table = probe["response_uv"]
        table["lower"] = table["upper"] = table["values"]
        probe.update(slide_uv=[0., -.2], fit_response=True, truncation_bound=True,
                     delay_knots_s=[-.001, -.00025, 0., .001])
        probe["readout"].update(initial_m=1.e-5, tau_s=.001)

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        row = read()
        best = row["slide"]["delay_fit"]
        self.assertEqual(best["minimum_peak_m"], row["slide"]["all_modes_delay_fit"]["minimum_peak_m"])
        self.assertLess(best["minimum_peak_m"][1], row["delay_fit"]["minimum_peak_m"][1])
        witness = best["witness"]
        self.assertGreater(witness["slide_fraction"], 0.)
        del probe["slide_uv"], probe["delay_knots_s"], probe["log"]
        probe.update(fit_response=False, windows_s=(np.array(probe["windows_s"])+best["delay_s"]).tolist(),
                     patch_m=(np.array(probe["patch_m"])-[0, 0, .08*witness["slide_fraction"]]).tolist())
        np.testing.assert_allclose(read()["predicted_m"], witness["predicted_m"], atol=1.e-18, rtol=0.)

    def test_omitted_motion_affects_both_position_and_profile(self):
        data = calibrated()
        probe = data["relative_probes"]["side"]
        probe.update(slide_uv=[0., -.2], fit_response=True, tail_correction=True,
                     delay_knots_s=[-.001, 0., .001], axis=[.8, 0, .6])
        data["count"] = 2

        def read():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]

        joint = read()["slide"]["all_modes_delay_fit"]
        del data["count"]
        direct = read()["slide"]["delay_fit"]
        self.assertLessEqual(joint["minimum_peak_m"][0], direct["minimum_peak_m"][1])
        self.assertGreaterEqual(joint["minimum_peak_m"][1], direct["minimum_peak_m"][0])
        witness = joint["witness"]
        del probe["slide_uv"], probe["delay_knots_s"], probe["log"]
        probe.update(fit_response=False, windows_s=(np.array(probe["windows_s"])+joint["delay_s"]).tolist(),
                     patch_m=(np.array(probe["patch_m"])-[0, 0, .08*witness["slide_fraction"]]).tolist())
        probe["response_uv"]["values"] = witness["values"]
        actual = np.asarray(read()["predicted_m"])
        lo, hi = np.asarray(witness["predicted_intervals_m"]).T
        self.assertTrue(np.all((lo <= actual) & (actual <= hi)))
