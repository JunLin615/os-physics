from itertools import product
import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.base_probe_calibration import extrema
from os_physics.project import run


def calibrated():
    data = request()
    p = data["relative_probes"]["side"]
    del p["point_m"]
    p["patch_m"] = [[0., 0., .1], [.2, 0., .1], [0., 0., .5]]
    p["response_uv"] = dict(u=[0., .25, 1.], v=[0., 1.], values=[[1., 1.]]*3,
                            lower=[[0., 0.]]*3, upper=[[2., 3.]]*3)
    p["readout"] = dict(tau_s=.0001, initial_m=.1e-6)
    return data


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
