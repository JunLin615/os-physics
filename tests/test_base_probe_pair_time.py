from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_pair_time import coefficients, weight, weights
from benchmarks.base_probe_ritz_time import reference
from benchmarks.base_probe_staggered import CROSS, TAU


class FirstPairTime(unittest.TestCase):
    def test_independent_poles_at_both_gates(self):
        for shift in (0., 398.3e-9):
            gate = CROSS.windows[-1]-shift
            for drive in CROSS.drive.T:
                value, radius = weight(Q(4828), drive, gate)
                exact, = reference([4828.], [1.], -drive[:, None], CROSS.times, TAU, gate, 90)
                self.assertLess(abs(value-Q(str(exact))), radius)
                self.assertLess(radius, Q(1, 10**31))

    def test_perturbed_square_and_long_window(self):
        gate = CROSS.windows[-1]
        mode = dict(eigenvalue_interval_per_s2=[4827., 4829.])
        for drive, (center, err) in zip(CROSS.drive.T, weights(mode, gate), strict=True):
            for lam in (4827., 4829.):
                value, radius = weight(Q(lam), drive, gate)
                self.assertLess(abs(value-center)+radius, err)
        with self.assertRaises(ValueError):
            weight(Q(4827), CROSS.drive[:, 0], [.013, .04])

    def test_gram_correction_with_mixed_columns(self):
        s = dict(mass=np.diag([2., 3., 4.]), read=np.eye(3), loads=np.eye(3))
        basis = np.array([[1., 2.], [2., 2.], [0., 0.]])
        maps = coefficients(s, basis)
        for i, row in enumerate(maps):
            for j, (both, last) in enumerate(row):
                self.assertEqual(both, Q(1, 2+i) if i == j < 2 else 0)
                self.assertEqual(last, Q(1, 5) if max(i, j) < 2 else 0)
