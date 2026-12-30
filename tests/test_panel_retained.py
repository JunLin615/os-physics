import unittest
from unittest.mock import patch

from benchmarks.panel_sample_design import holdout_margin


class RetainedFit(unittest.TestCase):
    def test_already_excluded_before_holdout(self):
        # Pairwise widths 1 about 0 and 4 each need another 1, i.e. 0.5 per reading.
        # The withheld value is arbitrary and must not affect this result.
        base = [([1, 0], 6), ([-1, 0], 6)]
        for value in (0, 1000):
            rows = [([1, 0], 1), ([1, 0], 5), ([1, 0], value+1),
                    ([-1, 0], 1), ([-1, 0], -3), ([-1, 0], 1-value)]
            r = holdout_margin(base, rows, [1, 2, 3], [3])
            self.assertIn("unresolved", r)
            self.assertNotIn("extra_radius_K", r)
            self.assertTrue(r["retained_separated"])
            self.assertEqual(r["retained_extra_radius_K"], [.5, .5])

    def test_failed_basis_is_not_exclusion(self):
        for trial in (None, [0]):
            with patch("benchmarks.panel_sample_design.optimize", side_effect=[None, trial]):
                r = holdout_margin([], [([0], 0)]*2, [1, 2], [2])
                self.assertFalse(r.get("retained_separated"))
                self.assertIn("unresolved", r)
