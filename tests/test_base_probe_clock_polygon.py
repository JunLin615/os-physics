from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_clock_polygon import clock_polygon
from benchmarks.base_probe_signed_wave import common_clock


def wave(times, errors, linear=False):
    return dict(times_s=times, samples_m=[(t, t) if linear else (0, 0) for t in times],
                interpolation_m=errors)


class ClockPolygon(unittest.TestCase):
    labels = Q(1, 4), Q(1, 2)
    zero = wave([0, 1], [0])

    def test_exact_offset_cancellation_and_split(self):
        a = wave([0, *self.labels, 1], [0]*3, True)
        box = common_clock(a, self.zero, self.labels)
        polygon = clock_polygon(a, self.zero, self.labels)
        self.assertGreater(polygon["polygons"], 1)
        self.assertEqual(polygon["change_pm"], [249975000000, 250025000000])
        self.assertLess(polygon["change_pm"][1], box["change_pm"][1])
        self.assertGreater(polygon["change_pm"][0], box["change_pm"][0])

    def test_interior_and_boundary(self):
        for center in (10, -1):
            times = [t+Q(center+d, 10**6) for t in self.labels for d in (-100, 100)]
            a = wave(times, [Q(1, 10**12), 0, Q(1, 10**12)])
            result = clock_polygon(a, self.zero, self.labels)
            peak = result["upper_clock"]
            self.assertEqual(Q(peak["offset_us"]), max(0, center))
            if center > 0:
                self.assertEqual(Q(peak["rate_ppm"]), 0)
                self.assertEqual(result["change_pm"], [-2, 2])
            else:
                # Project (-1,-1) µs on (.25,.5) µs/ppm.
                self.assertEqual(Q(peak["rate_ppm"]), -Q(12, 5))
                self.assertLess(result["change_pm"][1], 2)

    def test_reject_invalid(self):
        for labels in ((0, 0), (1, 0), (-1, 0), (0, 1)):
            with self.assertRaises(ValueError):
                clock_polygon(self.zero, self.zero, labels)

    def test_distinct_knots_and_uncertain_samples(self):
        x, y = self.labels
        a = wave([0, x, y, 1], [1, 0, 2], True)
        a["samples_m"][2] = (Q(3, 8), Q(5, 8))
        b = wave([0, x+Q(1, 10**5), y-Q(1, 10**5), 1], [0, 2, 1])
        result = clock_polygon(a, b, self.labels)
        lo, hi = result["change_pm"]
        grid = common_clock(a, b, self.labels, divisions=4)
        self.assertLessEqual(grid["change_pm"][0], lo)
        self.assertGreaterEqual(grid["change_pm"][1], hi)
        for sample in grid["samples"]:
            p, q = sample["change_pm"]
            self.assertLessEqual(lo, p)
            self.assertGreaterEqual(hi, q)
