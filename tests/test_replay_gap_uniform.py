from functools import wraps
import unittest
from unittest.mock import patch

from benchmarks.replay_gap_uniform import experiment
from os_physics import solid


class Uniform(unittest.TestCase):
    def test_detached_and_attached(self):
        for offset, expected in ((-10000, True), (10000, False)):
            row = experiment(offset)
            for label in ("native", "uniform"):
                self.assertEqual(row[label]["compression_N"] > 0, expected)
            self.assertEqual(len(row["temperature_error_K"]), 30)

    def test_failed_trial_preserved(self):
        original = solid._assemble
        calls = []

        @wraps(original)
        def fail_first(*args, **kwargs):
            if not calls:
                calls.append(True)
                raise ValueError("stop equilibrium did not converge in 64 steps")
            return original(*args, **kwargs)

        with patch.object(solid, "_assemble", fail_first):
            row = experiment(10000)
        self.assertIn("unresolved", row["native"])
        self.assertEqual(row["uniform"]["compression_N"], 0.)
