import unittest

import numpy as np

from benchmarks.feedback_solid_adaptive import refine
from benchmarks.feedback_solid_bdf_coupled import advance
from benchmarks.feedback_solid_turn_delay import passages


class EventTest(unittest.TestCase):
    def run_ramp(self, attempts, samples, levels, event):
        return refine(advance, np.zeros(1), np.zeros((1, 1)), np.eye(1),
                      lambda x: np.ones(1), 1., 1, scales=(1., 1.),
                      observe=lambda t, d: samples.append((t, d[0])),
                      tolerance=1e-9, levels=levels, attempts=attempts,
                      event=event, event_step_s=1/128)

    def test_two_crossings_between_coarse_samples(self):
        attempts, samples = [], []
        final, info = self.run_ramp(attempts, samples, 5,
                                    lambda x: (x[0]-.21)*(x[0]-.28))
        self.assertFalse(attempts[0]["coarse_hit"])
        self.assertTrue(attempts[0]["fine_hit"])
        self.assertTrue(attempts[0]["event_split"])
        self.assertAlmostEqual(final[0], 1.)
        self.assertAlmostEqual(info["input_J"], 1.)
        times, data = zip(*samples)
        self.assertTrue(np.all(np.diff(times) > 0))
        self.assertLess(info["steps"], 128)
        for threshold in (.21, .28):
            (a, b), = passages(times, data, threshold)
            self.assertTrue(a < threshold < b)
            self.assertLessEqual(b-a, 1/128)

    def test_exact_hit_and_exhaustion(self):
        attempts, samples = [], []
        with self.assertRaisesRegex(RuntimeError, "exhausted"):
            self.run_ramp(attempts, samples, 0, lambda x: x[0]-.5)
        self.assertTrue(attempts[0]["event_split"])
        self.assertFalse(samples)

    def test_invalid_event(self):
        with self.assertRaisesRegex(ValueError, "nonfinite event"):
            self.run_ramp([], [], 1, lambda x: np.nan)
