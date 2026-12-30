from fractions import Fraction as Q
import unittest

from benchmarks.shoe_deposit_moments import moments, contrast


def row(i, x, heat, over=False):
    return dict(piece=i, source_bin=1, shoe_yz_m=(x, 0.), shoe_J=heat/2, platen_J=heat/2,
                fraction=[.5, 1.], full_over=over)


def pulse(t, position=(.25, .5)):
    return dict(step=1, steps=4, step_s=.25, offset_s=t, platen_yz_m=position,
                direction=dict(time=[.25, .5]))


class Deposits(unittest.TestCase):
    def test_positions_and_offsets(self):
        group, flags = moments([row(0, 0, 2), row(1, 0, 1, True)],
                               [pulse(.125), pulse(0, (0, 1))], 2)
        for name in ("outside_time", "full_over", "outside_and_over"):
            self.assertEqual(flags[name], [1])
        self.assertEqual(flags["max_distance_s"], .0625)
        self.assertEqual(flags["time_defect_J_s"], [-.125, .0625])
        self.assertEqual(flags["no_float_offset"], [])
        self.assertEqual(group[1, (0, 0)], [3, 1, Q(1, 2), 2])

    def test_no_float(self):
        p = pulse(.125)
        p["direction"]["time"] = [.1, .1]
        r = row(1, 0, 1)
        r["fraction"] = [.5, .8]
        _, flags = moments([r], [p], 2)
        self.assertEqual(flags["no_float_offset"], [1])

    def test_split_and_exchange(self):
        a = moments([row(0, 0, 2)], [pulse(.125)], 2)[0]
        b = moments([row(1, 0, 1), row(2, 0, 1)], [pulse(0), pulse(.25)], 2)[0]
        self.assertFalse(any(contrast(a, b)["delta"].values()))
        c = moments([row(3, 1, 2)], [pulse(.125)], 2)[0]
        result = contrast(a, c)
        self.assertEqual(result["sum_abs_group"]["heat_J"], 4)
        self.assertEqual(result["delta"]["heat_J"], 0)

    def test_reject_incomplete(self):
        with self.assertRaises(ValueError):
            moments([row(0, 0, 1)], [], 2)
        with self.assertRaises(ValueError):
            moments([row(0, 0, 1)], [pulse(.125)], 3)
