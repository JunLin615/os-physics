import json
from pathlib import Path
import unittest

from os_physics.angle_stability import solve


def sample(sources):
    return solve(source="synthetic", sample_rate_Hz=8, angles_rad={"x": [0]*6, "y": [0]*6},
                 average_counts=[1], shared_sources=sources)["averages"][0]


class SharedSpectrum(unittest.TestCase):
    def test_quadrature(self):
        data = json.loads(Path("studies/angle_shared.json").read_text())
        first, second = solve(**data)["averages"]
        self.assertEqual(first["pairs"], 5)
        self.assertEqual(second["pairs"], 1)
        for row in (first, second):
            pair = row["differential_gaussian"]
            self.assertEqual(pair[0][1], pair[1][0])
            self.assertEqual(pair[0][0]["variance_std_rad2"], 0)
            self.assertAlmostEqual(pair[0][1]["expected_variance_rad2"]*1e12, 2)
        self.assertAlmostEqual(second["differential_gaussian"][0][1]["variance_std_rad2"]*1e12,
                               2*2**.5)

    def test_signed_noise_and_common_motion(self):
        row = sample([dict(rms_rad=dict(y=-2, x=2)), dict(frequency_Hz=4,
                      rms_rad=dict(x=[2**50, 1], y=[2**50+1, 1]))])
        self.assertEqual(row["differential_gaussian"][0][1]["expected_variance_rad2"], 18)
        self.assertEqual(row["fixed_mask_gaussian"][0]["expected_variance_rad2"], 2**101)

    def test_invalid_and_underflow(self):
        for sources in [[], [{}], [dict(rms_rad={"x": 0})],
                        [dict(rms_rad=dict(x=1, y=2), frequency_Hz=0)]]:
            with self.assertRaises(ValueError):
                sample(sources)
        with self.assertRaises(ArithmeticError):
            sample([dict(rms_rad=dict(x=1e-200, y=0))])

    def test_lagged_quadrature(self):
        row = sample([dict(frequency_Hz=2, rms_rad=dict(x=[1, 0], y=[0, 1]))])
        pair = row["joint_gaussian"][0][1]
        self.assertEqual(pair["expected_allan_covariance_rad2"], 0)
        # Five starts, eight ordered pairs separated by one and four by three.
        self.assertAlmostEqual(pair["variance_estimator_covariance_rad4"], 24/25)

    def test_dense_signed_fold(self):
        import numpy as np
        x = [0]*12
        x[5] = None
        sources = [dict(frequency_Hz=f, rms_rad=dict(x=[1, 0], y=[0, 1])) for f in [1, 10]]
        sources.append(dict(rms_rad=dict(x=2, y=-1)))
        row = solve(source="synthetic", sample_rate_Hz=8, angles_rad={"x": x, "y": [0]*12},
                    average_counts=[2], shared_sources=sources)["averages"][0]
        d = np.zeros((5, 12))
        for line, start in zip(d, [0, 1, 6, 7, 8]):
            line[start:start+4] = [-.5, -.5, .5, .5]
        phase = np.subtract.outer(np.arange(12), np.arange(12))*np.pi/4
        cross = np.sin(phase)+np.sin(10*phase)-2*np.eye(12)
        filtered = d @ cross @ d.T/2
        pair = row["joint_gaussian"][0][1]
        self.assertEqual(pair, row["joint_gaussian"][1][0])
        self.assertAlmostEqual(pair["expected_allan_covariance_rad2"], np.trace(filtered)/5)
        self.assertAlmostEqual(pair["variance_estimator_covariance_rad4"],
                               2*np.linalg.norm(filtered)**2/25)
        for i in range(2):
            self.assertAlmostEqual(row["joint_gaussian"][i][i]["variance_estimator_covariance_rad4"],
                                   row["fixed_mask_gaussian"][i]["variance_std_rad2"]**2)
