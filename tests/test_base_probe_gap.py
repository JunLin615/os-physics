from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_gap import bounds, dual_norm, upward
from benchmarks.base_probe_reversal import patch_system
from scipy.linalg import eigh


class PatchGap(unittest.TestCase):
    def test_chain_and_rounding(self):
        m = np.array([[2., 1.], [1., 3.]])
        norm = dual_norm(m, 1, [Q(2), Q(-1)])
        self.assertLessEqual(Q(18, 5), norm**2)
        self.assertAlmostEqual(float(norm**2), 3.6)
        self.assertGreaterEqual(Q(upward(Q(1, 3))), Q(1, 3))
        with self.assertRaises(ValueError):
            dual_norm(m, 2, [Q(2), Q(-1)])
        with self.assertRaises(ValueError):
            dual_norm(-m, 1, [Q(2), Q(-1)])

    def test_rotated_and_leaking_pair(self):
        # Two discarded coordinates in the floor check are 1 and 2.
        s = dict(mass=np.eye(3), stiffness=np.diag([8000., 4000., 4001.]),
                 read=np.eye(3), loads=np.eye(3))
        trial = np.array([[1e-6, 0.], [1., -.01], [.01, 1.]])
        report = bounds(s, trial, 1)
        basis = np.linalg.qr(trial)[0]
        difference = basis @ basis.T-np.diag([0., 1., 1.])
        self.assertLessEqual(np.linalg.norm(difference, 2), report["pair"]["projector_norm_upper"])
        self.assertTrue(np.all(abs(difference) <= report["pair"]["read_load_abs_error"]))
        for i, row in enumerate(report["modes"]):
            lo, hi = row["eigenvalue_interval_per_s2"]
            self.assertLessEqual(lo, 4000+i)
            self.assertGreaterEqual(hi, 4000+i)
            v = trial[:, i]/np.linalg.norm(trial[:, i])
            self.assertLessEqual(np.linalg.norm(np.outer(v, v)-np.diag(np.eye(3)[i+1]), 2),
                                 row["projector_norm_upper"])
        s["stiffness"][2, 2] = 4000.
        with self.assertRaisesRegex(ArithmeticError, "not isolated"):
            bounds(s, trial, 1)
        s["stiffness"][0, 0] = 3000.
        with self.assertRaises(np.linalg.LinAlgError):
            bounds(s, trial, 1)

    def test_patch_small(self):
        s = patch_system(2)
        _, basis = eigh(s["stiffness"], s["mass"])
        report = bounds(s, basis[:, :2], 9)
        self.assertGreater(report["gap_lower_per_s2"], 0)
        self.assertLess(report["pair"]["projector_norm_upper"], 1e-8)
