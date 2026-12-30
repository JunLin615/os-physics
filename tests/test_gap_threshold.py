from fractions import Fraction as Q
from math import ulp
import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.replay_gap_threshold import detach, form, offsets


class Threshold(unittest.TestCase):
    def test_partition(self):
        point = np.array([.3, .4, .3000000000000001])
        weights = form(point)
        self.assertEqual(sum(weights), 1)
        a, b = map(Q, point.tolist()[:2])
        self.assertEqual(weights[3]/4, a*b)
        self.assertEqual(weights[0]+(weights[3]+weights[4])/2, a)
        with self.assertRaises(ValueError):
            form(np.array([.5, .6, -.1]))

    def test_subspacing(self):
        value = Q(2.4e-6)+Q(ulp(2.4e-6))/3
        a, b = offsets(value, Q(ulp(2.4e-6))/7)
        self.assertLessEqual(a, Q(4, 21))
        self.assertGreaterEqual(b, Q(10, 21))
        self.assertLess(b, .5)

    def test_detached_coercivity(self):
        k = eye(3, format="csr")
        u, error = detach(k, np.ones(3), k)
        self.assertEqual(u, [1]*3)
        self.assertLess(error, 1.e-35)
        self.assertIsNone(detach(-k, np.ones(3), k))
