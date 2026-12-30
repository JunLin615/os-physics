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
