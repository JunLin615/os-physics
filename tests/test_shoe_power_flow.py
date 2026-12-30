from fractions import Fraction as Q
import unittest

from benchmarks.shoe_power_flow import audit, envelope
from benchmarks.shoe_work_rates import minimum


def piece(initial, change, caps=(1, 1), work=1):
    return dict(piece=0, fraction=[0, 1], nodes=[0, 1], source_bin=0, shoe_yz_m=[0, 0],
                bary=[[1, 0, 0], [0, 0, 0]], shoe_J=work, platen_J=0, work_J_m2=work,
                chord=dict(initial_Pa=initial, change_Pa=change, cap_Pa=caps,
                           stiffness_Pa_m=1, interval=[0, 1]))


class Power(unittest.TestCase):
    def test_reversal(self):
        row = piece((-1, 0), (4, 0), work=2)
        lines, excluded = envelope(row, rounded=False)
        self.assertFalse(excluded)
        # Initially unloading. Free-direction bound alone would admit 1 J.
        self.assertEqual(minimum(lines, lines, 0, Q(1, 4)), 0)
        self.assertEqual(minimum(lines, lines), Q(5, 2))
        rounded, _ = envelope(row)
        self.assertGreaterEqual(minimum(rounded, rounded), Q(5, 2))

    def test_radial_slip(self):
        for caps, v, work in [((1, 0), 0, .5), ((1, 2), 3, 3), ((1, 1), 2, 2)]:
            row = piece((1, 0), (v, 0), caps, work)
            lines, _ = envelope(row, rounded=False)
            self.assertEqual(minimum(lines, lines), work)
            rounded, _ = envelope(row)
            self.assertGreaterEqual(minimum(rounded, rounded), work)

    def test_disk_and_deficit(self):
        row = piece((2, 0), (1, 0), work=2)
        out = audit([row], [row], 0, 0, rounded=False)
        for name, ids in out["flags"].items():
            self.assertEqual(ids, [(0, 0), (1, 0)])
            self.assertEqual(out["involved_J"][name], [1, 1])
        row = piece((1, 2**-30), (1, 0))
        self.assertTrue(envelope(row, rounded=False)[1])
        self.assertFalse(envelope(row)[1])

    def test_joint_time_and_position(self):
        row = piece((-1, 0), (4, 0), work=2)
        trial = piece((1, 0), (4, 0), work=4)
        trial["bary"] = [[1, -1, 0], [0, 1, 0]]
        eps = Q(.01)/4
        self.assertEqual(audit([row], [trial], eps, 2, rounded=False)["matched_J"], [0, 0])
        shifted = audit([row], [trial], eps, 2, rounded=False, offset=-3*eps)
        self.assertEqual(shifted["matched_J"], [2, 2])

    def test_rotating_normal(self):
        # Fixed unit radius, initial normal along y, trial along x.
        # The exact projection is 2*tanh(2t), work = log(cosh(2)).
        from math import cosh, log
        row = piece((0, 1), (2, 0), work=2)
        row["fraction"] = [.25, .75]
        lines, _ = envelope(row, rounded=False)
        for i in range(4):
            start, stop = Q(i, 4), Q(i+1, 4)
            cap = minimum(lines, lines, Q(1, 4)+start/2, Q(1, 4)+stop/2)
            self.assertGreater(cap, log(cosh(2*stop)/cosh(2*start)))
        with self.assertRaises(ValueError):
            envelope(piece((0, 1), (2, 0), caps=(1, -1)))
