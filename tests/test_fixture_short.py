from fractions import Fraction
import unittest

from benchmarks.fixture_short import durations, summarize


def rows(values, times=None):
    if times is None:
        times = range(len(values))
    return [dict(time_s=t, tilt_nrad=v+20.) for t, v in zip(times, values)]


class ShortExposure(unittest.TestCase):
    def test_pair_hidden_inside_one_interval(self):
        # Integrated excess on [1,3] is (t-2)^2 - 1/2.
        result = durations(rows([3., -2., 2.], [0, 1, 3]), 20.)
        first, last = result["root_brackets_s"]
        self.assertLess(first[1], 2.)
        self.assertGreater(last[0], 2.)
        for a, b in (first, last):
            fa, fb = [(Fraction(t)-2)**2-Fraction(1, 2) for t in (a, b)]
            self.assertLess(fa*fb, 0)
            self.assertLess(b-a, 1.e-14)
        self.assertAlmostEqual(result["final_margin_nrad"], 1./6)

    def test_tangent_and_flat(self):
        result = durations(rows([4., -2., 2.], [0, 1, 3]), 20.)
        self.assertEqual(result["root_brackets_s"], [[2., 2.]])
        result = durations(rows([2., -1., 0., 0., 0., 2.]), 20.)
        self.assertEqual(result["equal_intervals_s"], [[2., 4.]])
        self.assertEqual(result["root_brackets_s"], [])
        result = durations(rows([0., 0., 0.]), 20.)
        self.assertEqual(result["equal_intervals_s"], [[0., 2.]])

    def test_subsampling_can_hide_an_event(self):
        result = summarize(dict(history=rows([1., -3., 1.])))
        (lo, hi), = result["all_samples"]["root_brackets_s"]
        self.assertLessEqual(lo, .5)
        self.assertGreaterEqual(hi, .5)
        self.assertLess(hi-lo, 1.e-14)
        self.assertEqual(result["alternate_samples"]["root_brackets_s"], [])
        partial = summarize(dict(history=rows([1., -3.]), unresolved="failed"))
        self.assertNotIn("all_samples", partial)

    def test_validation(self):
        for invalid in ([], rows([1.]), rows([0., 1.], [0., 0.]), rows([1., float("inf")])):
            with self.assertRaises(ValueError):
                durations(invalid, 20.)
