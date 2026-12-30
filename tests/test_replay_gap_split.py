import unittest

import numpy as np

from benchmarks.replay_gap_split import split


class Split(unittest.TestCase):
    def test_face_superposition(self):
        report = split()
        self.assertEqual(len(set(report["node_ids"])), 15)
        self.assertLess(report["reference_excess_m"], 0)
        parts = report["contributions"]
        total = sum(np.array(parts[k]["normal_m"]) for k in ("temperature", "load", "stiffness"))
        np.testing.assert_allclose(parts["total"]["normal_m"], total, atol=1.e-31, rtol=0)
        # An omitted edge force is O(100 N), even a mistaken face vertex
        # share overwhelmingly exceeds any binary assembly differences.
        for row in parts.values():
            self.assertLess(row["rhs_inf_N"], 1.e-8)
