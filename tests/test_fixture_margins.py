import unittest
from unittest.mock import patch

from benchmarks.fixture_margins import assess
from benchmarks.fixture_refine import study


class Margins(unittest.TestCase):
    def setUp(self):
        with patch("benchmarks.fixture_refine.brick", return_value=dict(tilt_rad=-21e-9)), \
             patch("benchmarks.fixture_refine.summarize", return_value=dict(tilt_rad=19e-9)):
            self.groups = list(study())

    def test_complete(self):
        row = assess(self.groups, 20)
        self.assertTrue(row["complete"])
        self.assertTrue(row["observed_disagreement"])
        self.assertEqual(row["rows"][0]["margins_nrad"], [-1., -1.])
        self.assertFalse(assess(self.groups, 21)["observed_disagreement"])

    def test_failure_and_missing(self):
        self.groups[0]["rows"][0]["unresolved"] = "iteration"
        result = assess(self.groups[:-1], 20)
        self.assertFalse(result["complete"])
        self.assertEqual(len(result["missing"]), 8)
        self.assertEqual(result["failures"][0]["reason"], "iteration")
        self.assertIsNone(result["rows"][0]["start_change_nrad"])
        with self.assertRaises(ValueError):
            assess(self.groups*2, 20)
