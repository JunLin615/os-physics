import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_frozen import at_vertices, study


class FrozenReplay(unittest.TestCase):
    def test_affine_corner_registration(self):
        i, j, k = np.indices((21, 5, 3))
        xyz = [[.02, .008, .004], [0., .004, .004], [.002, 0., 0.]]
        result = at_vertices((i+10*j+100*k).ravel(), xyz, 1, 1)
        np.testing.assert_array_equal(result, [260, 220, 2])
        for x in (-.002, .001, .022):
            with self.assertRaises(ValueError):
                at_vertices(i, [[x, 0., 0.]], 1, 1)

    def test_active_control_and_feedback(self):
        control, active = study(1, 1, depth=1)
        expected = .020*.008*1.08/(.004/100+1/2500)
        self.assertAlmostEqual(control["total_W"], expected, places=10)
        self.assertLess(control["affine_error_K"], 1e-10)
        self.assertGreater(active["total_W"], expected)
        for row in (control, active):
            self.assertGreater(row["frozen_N"], 0.)
            self.assertGreater(row["brick_N"], 0.)
            self.assertAlmostEqual(row["frozen_minus_brick_nrad"],
                                   row["frozen_nrad"]-row["brick_nrad"])

    def test_failed_replay_keeps_source(self):
        with patch("benchmarks.fixture_frozen.solid.solve", side_effect=ArithmeticError("stop")):
            row = next(study(1, 1))
        self.assertIn("brick_nrad", row)
        self.assertEqual(row["unresolved"], "stop")
        self.assertNotIn("frozen_nrad", row)
