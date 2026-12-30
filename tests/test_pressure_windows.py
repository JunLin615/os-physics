from fractions import Fraction as Q
import unittest

from benchmarks.stop_hidden import setup
from os_physics import solve
from os_physics._pressure_windows import integrate, windows


class Windows(unittest.TestCase):
    def test_split_and_union(self):
        # (t-1/4)(t-3/4) has positive tails. A second sample with
        # 1/2-t overtravel extends only the first interval.
        rows = windows([3, 1], [-1, 0], [3, -1])
        self.assertEqual(rows, [[0, Q(1, 2)], [Q(3, 4), 1]])
        result = integrate(rows, 0., 1., lambda t: t*t, 2)
        self.assertAlmostEqual(sum(x["gauss_N_s"] for x in result), (1/8+1-27/64)/3)

    def test_tangency_and_resolution(self):
        self.assertEqual(windows([-1], [0], [-1]), [])
        self.assertEqual(windows([1], [0], [1]), [[0, 1]])
        self.assertEqual(windows([0], [0], [0]), [])
        with self.assertRaisesRegex(ValueError, "resolution"):
            integrate([[0, 1]], 1.e16, 1.e16+2, lambda t: 0., 2)

    def test_reversal(self):
        case, reference = setup(8)
        request = case["thermal"]["stop_crossings"]["readout"]
        request.update(free_peak=True, window_panels=1)
        row = solve(case)["fields"]["stop_crossings"]["readout"]
        self.assertAlmostEqual(row["gauss_N_s"], reference["impulse_N_s"])
        self.assertGreater(row["trapezoid_N_s"], row["gauss_N_s"])
        window, = row["intervals"][0]["candidate_windows"]
        for actual, expected in zip(window["window_s"], [4.125, 4.625]):
            self.assertAlmostEqual(actual, expected)
        request["free_peak"] = False
        with self.assertRaisesRegex(ValueError, "window_panels"):
            solve(case)
