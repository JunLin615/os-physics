from fractions import Fraction as Q
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import eye

from benchmarks.replay_gap_box import adjoint, box


class GapBox(unittest.TestCase):
    def test_three_independent_midpoints(self):
        # One triangle, K=I. The mean load is split between three mids,
        # so the P2 sum peaks at 4/9 at the centroid. With detached approach 1 and gap 1/4,
        # the lower bound is (3/4)/(4/9+1/(spring*area)).
        k = eye(18, format="csr")
        f = np.tile([.6, .8, 0.], 6)
        _, data = adjoint(k, f, k, np.zeros(18), [list(range(6))],
                          [Q(1, 4)]*6, 10000., lam=1.)
        self.assertGreaterEqual(data["peak_m_N"], Q(4, 9))
        self.assertAlmostEqual(data["lower_N"], 27/52)

    def test_open_corner(self):
        with patch("benchmarks.replay_gap_box.study", return_value=dict(minimum_excess_m=0)):
            self.assertIn("unresolved", box([4, 2, 1]))

    def test_changed_load(self):
        def changed(*args, verify, signs, **kwargs):
            k = eye(1, format="csr")
            verify(k, np.array(signs), k, [], [], 1.)
            return {}
        with patch("benchmarks.replay_gap_box.study", side_effect=changed):
            with self.assertRaisesRegex(ValueError, "different stored systems"):
                box([4, 2, 1])
