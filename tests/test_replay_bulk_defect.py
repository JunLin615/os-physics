from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.replay_bulk_defect import audit, upward


class BulkDefect(unittest.TestCase):
    def test_omitted_and_equal(self):
        # Unit right tetrahedron with identity engineering-strain tensor.
        a = dict(analysis="test", calls=1,
                 nodes=[[0,0,0], [1,0,0], [0,1,0], [0,0,1]],
                 cells=[[list(range(12)), np.eye(6).tolist()]], entries=[[0, 0, .25]])
        b = dict(a, entries=[[0, 0, .25], [0, 3, -.125]])
        result = audit(a, b)
        groups = result["groups"]
        self.assertEqual(result["all_entries"]["entries"], 144)
        self.assertGreater(groups["omitted"]["exact_nonzero"], 0)
        self.assertEqual(groups["equal"]["stored"]["row_sum_upper_N_m"], .25)
        self.assertEqual(groups["support"]["current"]["row_sum_upper_N_m"], upward(Q(1, 24)))
        self.assertIsNone(groups["changed"]["stored"]["worst_dof"])
        self.assertIn("unresolved", audit(a, dict(b, calls=2)))

    def test_round_direction(self):
        for x in (Q(1, 3), Q(1, 10), Q(1, 2**1100)):
            self.assertGreaterEqual(Q(upward(x)), x)
            self.assertLess(Q(float(np.nextafter(upward(x), 0.))), x)
