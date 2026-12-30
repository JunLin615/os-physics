import unittest

import numpy as np

from benchmarks.base_probe_wave_drag import modes, request
from benchmarks.base_probe_wave_locus import clip, minimum, study
from os_physics.project import run


class Locus(unittest.TestCase):
    def test_clipped_area(self):
        total = 0.
        for points in ([[0, 0], [1, 0], [1, 1]], [[0, 0], [1, 1], [0, 1]]):
            triangle = np.asarray(points, float)
            weights = clip(triangle, [.1, .2], [.8, .9])
            np.testing.assert_allclose(weights.sum(axis=1), 1.)
            self.assertTrue((weights >= 0).all())
            y, z = (weights @ triangle).T
            total += (y @ np.roll(z, -1)-z @ np.roll(y, -1))/2
        self.assertAlmostEqual(total, .49)

    def test_interior_conflicting_gates(self):
        values = np.array([[[0., 0.], [0., 3.]], [[2., 0.], [0., 0.]]])
        lo, hi, w, _ = minimum(values, 1e-8, 10)
        self.assertAlmostEqual(lo, 1.2)
        self.assertAlmostEqual(hi, 1.2)
        np.testing.assert_allclose(w, [.4, .6])
        lo, hi, _, _ = minimum(values, 1e-8, 1)
        self.assertLess(lo, hi)

    def test_witness_runs_in_base_history(self):
        out = study(6)
        self.assertTrue(out["resolved"])
        data = request(6)
        for probe in data["relative_probes"].values():
            probe["point_m"] = [.12]+out["minimum_witness_yz_m"]
        direct = run(data, "base_history")["relative_probes"]
        array = np.array([direct[a]["candidates"][0]["predicted_m"] for a in "xyz"]).T
        value = np.linalg.norm(array-modes()[0], axis=1).max()*1e9
        lo, hi = out["minimum_peak_nm"]
        self.assertLessEqual(lo, value)
        self.assertLessEqual(value, hi)
        with self.assertRaises(ValueError):
            study(z_mm=5)
