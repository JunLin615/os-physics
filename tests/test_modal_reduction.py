from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.modal_gate_box import averages
from os_physics.modal_reduction import scan


class Reduction(unittest.TestCase):
    def test_cut_cluster_and_cancellation(self):
        # With nearly equal responses of opposite sign, removing the
        # third mode increases rather than decreases the error.
        square = [1, 1, 4, 9]
        args = (np.eye(4), np.diag(square), square, np.eye(4))
        f = [[0, 0, 1, 1]]*2
        rows = [[0, 0, 1, -1], [0, 0, 2, -2]]
        rest = ([0, 1], f, rows, f, rows, [0]*4, [[0, .25]])
        kwargs = dict(mass_per_s=0, stiffness_s=0)
        report = scan(*args, [3, 1, 2], *rest, **kwargs)
        self.assertEqual(list(report), [3, 1, 2])
        self.assertIn("unresolved", report[1])
        for c in (2, 3):
            ref = averages(square[c:], [0]*(4-c), np.array(rows)[:, c:], [0, 1],
                           np.array(f)[:, c:], [[0, .25]])
            self.assertEqual(report[c]["intervals_m"], ref)
        self.assertLess(report[2]["intervals_m"][0][0][1],
                        -report[3]["intervals_m"][0][0][1])
        with self.assertRaises(ValueError):
            scan(*args, [2, 2], *rest, **kwargs)

    def test_contrast_error(self):
        # The true omitted response has projection 1 and the supplied
        # frozen projection is zero. The absolute contrast allowance
        # must include both signed terms.
        f = [[0, 1]]*2
        out = scan(np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
                   [0, 1], f, [0, 1], f, [0, 0], [0, 0], [[0, .1], [.2, .3]],
                   mass_per_s=0, stiffness_s=0, contrasts=[[-1, 2]])[1]
        self.assertEqual(out["intervals_m"], [[(Q(-3, 2), Q(3, 2))]])
