import math
import unittest

import numpy as np

from benchmarks.angle_selection import ensemble
from benchmarks.angle_stability import setup
from os_physics import solve
from os_physics.angle_stability import solve as record


def predict(x, m, white, lines, rate=8):
    return record(source="synthetic", sample_rate_Hz=rate, angles_rad={"a": x},
                  stationary={"a": dict(white_rad2=white, lines=lines)},
                  average_counts=[m])["averages"][0]["fixed_mask_gaussian"][0]


class Prediction(unittest.TestCase):
    def test_dense_covariance(self):
        x = [0]*12
        x[5] = None
        lag = np.subtract.outer(np.arange(12), np.arange(12))
        cov = 3*np.eye(12)+2*np.cos(2*np.pi*11*lag/8)
        d = np.zeros((5, 12))
        for row, i in zip(d, [0, 1, 6, 7, 8]):
            row[i:i+4] = [-.5, -.5, .5, .5]
        matrix = d @ cov @ d.T/2
        r = predict(x, 2, 3, [[11, 2]])
        self.assertAlmostEqual(r["expected_variance_rad2"], np.trace(matrix)/5)
        self.assertAlmostEqual(r["variance_std_rad2"], math.sqrt(2)*np.linalg.norm(matrix)/5)

    def test_one_pair_and_synchronous_lines(self):
        r = predict([0]*4, 2, 2, [[4, 100], [8, 100]])
        self.assertEqual(r["expected_variance_rad2"], 1)
        self.assertAlmostEqual(r["variance_std_rad2"], math.sqrt(2))

    def test_shutter_spectral_comparison(self):
        for rate in (500, 512):
            rows = solve(setup(rate))["sampling"]["averages"]
            lines = [[f, .5*(a*np.sinc(.00025*f))**2] for f, a in [(512, 1e-6), (64, 2e-7)]]
            for row in rows:
                r = predict([0]*16, row["samples"], 0, [[f, float(v)] for f, v in lines], rate)
                self.assertAlmostEqual(math.sqrt(r["expected_variance_rad2"]),
                                       row["allan_deviation_rad"][0], delta=1e-19)

    def test_selection(self):
        results = ensemble()
        for key in ("complete", "fixed"):
            self.assertAlmostEqual(results[key]["pooled_rad2"]/results[key]["stationary_rad2"], 1)
        self.assertAlmostEqual(results["threshold"]["pooled_rad2"]*1e12, .25)

    def test_invalid_spectrum(self):
        for white, lines in [(-1, []), (0, [[1, -1]]), (0, [[True, 1]]), (0, [[0]])]:
            with self.assertRaises(ValueError):
                predict([0]*2, 1, white, lines)
