import unittest

import numpy as np

from benchmarks.feedback_solid_adaptive import refine
from benchmarks.feedback_solid_bdf_coupled import advance


class AdaptiveFeedback(unittest.TestCase):
    def test_rejected_block_never_published(self):
        history, attempts = [], []

        def stiff(x, H, C, heat, duration, count, **options):
            if duration > .51:
                options["observe"](1, np.array([123.]))
                raise RuntimeError("coarse step failed")
            return advance(x, H, C, heat, duration, count, **options)

        final, info = refine(stiff, np.zeros(1), np.zeros((1, 1)), np.eye(1),
                             lambda x: np.array([2.]), 1., 1, scales=(0., 1.),
                             observe=lambda i, x: history.append((i, x[0])),
                             tolerance=1e-8, levels=1, attempts=attempts)
        self.assertAlmostEqual(final[0], 1.)
        self.assertAlmostEqual(info["input_J"], 1.)
        self.assertEqual(len(history), 8)
        for i, value in history:
            self.assertAlmostEqual(value, i*i)
        self.assertEqual(attempts[0]["unresolved"], "coarse step failed")
        self.assertEqual([r["accepted"] for r in attempts], [False, True, True])

    def test_exhaustion_retains_difference(self):
        attempts = []
        with self.assertRaisesRegex(RuntimeError, "exhausted"):
            refine(advance, np.ones(1), np.eye(1), np.eye(1), lambda x: 0*x,
                   1., 1, scales=(1., 1.), observe=lambda i, x: self.fail(),
                   tolerance=1e-9, levels=0, attempts=attempts)
        self.assertGreater(attempts[0]["difference_K"], 1e-9)
        self.assertFalse(attempts[0]["accepted"])

    def test_thermal_leg_times(self):
        from benchmarks.feedback_solid_turn_delay import study, track
        turn = study(4, 2, 3, rise=10.)
        result = track(turn, .0001, [1], tolerance=.1, levels=1)
        self.assertEqual(len(result["paths"]), 2)
        for row in result["paths"]:
            self.assertEqual(len(row["attempts"]), 2)
            self.assertTrue(np.all(np.diff(row["times_s"]) > 0))
            self.assertAlmostEqual(row["times_s"][-1], .0002)
            self.assertEqual(sum(leg["steps"] for leg in row["legs"]), len(row["times_s"])-1)
