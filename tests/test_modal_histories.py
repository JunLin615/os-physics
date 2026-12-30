from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.modal_pencil import _integers, _project
from os_physics.modal_reduction import scan, scan_histories


class Histories(unittest.TestCase):
    def test_exact_projection(self):
        basis = np.array([[Q(2, 3), 1, Q(-4, 5)], [Q(1, 17), 2**96, -3],
                          [2, 3, Q(1, 2**1023)]], object)
        rows = np.array([[Q(1, 2), Q(1, 3), Q(1, 5)], [Q(), Q(), Q()],
                         [Q(-11, 23), Q(2**100), Q(22, 7)]], object)
        np.testing.assert_array_equal(_project(rows, *_integers(basis, 3)), rows @ basis)

    def test_history_batch(self):
        from unittest.mock import patch
        from os_physics.modal_pencil import _certificate

        args = (np.eye(3), np.diag([1, 1, 4]), [1, 1, 4], np.eye(3))
        p = [[0, 0, 1], [0, 1, -1]]
        times = [0, 1, 2]
        windows = [[0, .25], [.5, 1]]
        cuts = [1, 2]
        forces = np.arange(27).reshape(3, 3, 3)
        loads = forces.copy()
        loads[2, 1, 2] += 1
        opts = dict(mass_per_s=0, stiffness_s=0, affine=True, offset_s=(0, .1))
        with patch("os_physics.modal_reduction._certificate", wraps=_certificate) as audit:
            reports = scan_histories(*args, iter(cuts), iter(times), loads, p, forces,
                                     p, [0]*3, iter(windows), **opts)
            self.assertEqual(audit.call_count, 1)
        for i, report in enumerate(reports):
            self.assertIn("unresolved", report[1])
            self.assertEqual(report, scan(*args, cuts, times, loads[i], p, forces[i], p,
                                          [0]*3, windows, **opts))
            self.assertEqual(report[2]["readout_error_m"][0] > 0, i == 2)
        for a, b in (([], []), (loads, forces[:2])):
            with self.assertRaises(ValueError):
                scan_histories(*args, cuts, times, a, p, b, p, [0]*3, windows, **opts)
