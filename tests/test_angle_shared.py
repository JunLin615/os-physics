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
