import unittest

from benchmarks.base_probe_brick_joint import common, compare


class SharedClock(unittest.TestCase):
    def test_disjoint_and_singleton(self):
        values = [[0., 2.], [2., 0.]]
        self.assertEqual(common([0., 1.], values, [0., 0.], .5)["outer_s"], [])
        exact = common([0., 1.], values, [0., 0.], 1.)
        self.assertEqual(exact["inner_s"], [[.5, .5]])
        self.assertEqual(exact["duration_s"], [0., 0.])

    def test_flat_and_merged(self):
        values = [[-2., 1.], [0., 1.], [2., 1.]]
        row = common([0., 1., 2.], values, [.5, 0.], 1.)
        self.assertEqual(row["inner_s"], [[.75, 1.25]])
        self.assertEqual(row["outer_s"], [[.25, 1.75]])
        self.assertEqual(common([0., 1., 2.], values, [3., 0.], 1.)["inner_s"], [])
        with self.assertRaises(ValueError):
            common([1., 1., 2.], values, [0., 0.], 1.)

    def test_shared_clock_subset(self):
        result = compare(1, 2, count=9, per_ms=10)
        for key in ("first", "second"):
            for actual, separate in zip(result["joint"]["duration_s"], result[key]["duration_s"]):
                self.assertLessEqual(actual, separate+1e-14)

    def test_invalid_cut_is_recorded(self):
        row = compare(1, 2, count=108)
        self.assertEqual(row["failed_n"], 1)
        self.assertIn("unresolved", row)
