import json
import math
from pathlib import Path
import unittest

from os_physics.angle_stability import solve
from os_physics.project import record, replay


def stats(a, b, m=1):
    return solve(source="synthetic", sample_rate_Hz=1, angles_rad=dict(a=a, b=b),
                 average_counts=[m])["averages"][0]


class AngleStability(unittest.TestCase):
    def test_gaps_and_replay(self):
        data = json.loads((Path(__file__).parents[1]/"studies/angle_stability.json").read_text())
        r = record(data, source="synthetic", revision="test", analysis="angle_stability",
                   readings={"averages/0/differential_deviation_rad/0/1": dict(unit="rad", absolute=0)})
        self.assertTrue(replay(json.loads(json.dumps(r)))["within"])
        rows = r["fields"]["averages"]
        self.assertEqual([row["pairs"] for row in rows], [5, 1, 0])
        self.assertNotIn("allan_deviation_rad", rows[2])
        self.assertAlmostEqual(rows[1]["differential_deviation_rad"][0][1]*1e6, math.sqrt(2))

    def test_alternating(self):
        a = [1, -1]*4
        b = [-v for v in a]
        self.assertEqual(stats(a, b)["allan_covariance_rad2"], [[2, -2], [-2, 2]])
        self.assertEqual(stats(a, b, 2)["allan_deviation_rad"], [0, 0])

    def test_common_motion(self):
        row = stats([0, 2**50], [0, 2**50+1])
        self.assertEqual(row["differential_deviation_rad"][0][1], math.sqrt(.5))

    def test_invalid(self):
        for a, b in [([1, 2], [1]), ([1, True], [1, 2]), ([1], [1])]:
            with self.assertRaises(ValueError):
                stats(a, b)
        with self.assertRaises(ArithmeticError):
            stats([0, 1e-180], [0, 0])
