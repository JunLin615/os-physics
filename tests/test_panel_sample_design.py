import unittest
from unittest.mock import patch

from benchmarks.panel_sample_design import indispensable


class SampleDesign(unittest.TestCase):
    def test_two_necessary_samples_from_separate_row_groups(self):
        # Minimize r >= 0. Only t=1 and t=3 together force r >= 1.
        base = [([0, -1], 0), ([1, 0], 3), ([-1, 0], 3)]
        rows = [([1, -1], -1), ([0, -1], 0), ([1, 0], 3),
                ([-1, 0], 3), ([0, -1], 0), ([-1, -1], -1)]
        r = indispensable(base, rows, [1, 2, 3], .5)
        self.assertEqual(r["required_s"], [1, 3])
        self.assertEqual(r["unique_minimum_count"], 2)
        self.assertEqual(r["reduced"]["minimum_outer_radius"], [1., 1.])
        self.assertIn("unresolved", indispensable(base, rows, [1, 2, 3], 1.))

    def test_redundancy_and_unverified_subsets(self):
        base = [([-1], 0)]
        rows = [([-1], -1)]*2
        r = indispensable(base, rows, [1, 2], 0.)
        self.assertEqual(r["required_s"], [])
        self.assertEqual(r["minimum_count"], 1)
        self.assertNotIn("unique_minimum_count", r)
        with patch("benchmarks.panel_sample_design.optimize", side_effect=[[1], None, [0], None]):
            r = indispensable(base, rows, [1, 2], 0.)
            self.assertEqual(r["required_s"], [2])
            self.assertIn("unresolved", r["deletions"][0])
        with self.assertRaises(ValueError):
            indispensable(base, rows, [1, 1], 0.)
