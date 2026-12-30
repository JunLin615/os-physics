from fractions import Fraction as F
import unittest

from benchmarks.panel_shared_start import shifted, study
from benchmarks.panel_variable_windows import study as independent, synthetic


class CommonStart(unittest.TestCase):
    def test_independent_targets_are_not_a_common_shift(self):
        record = synthetic()
        radius = F(.0002)
        expanded = shifted(record, -radius, radius)
        self.assertIn("adjustable_witness", independent(expanded, .0031, .001, .75)["full"])
        coarse = study(record, .0031, .001, .75, levels=0)
        self.assertFalse(coarse["excluded"])
        self.assertFalse(coarse["feasible_witness"])
        fine = study(record, .0031, .001, .75, levels=1)
        self.assertTrue(fine["excluded"])
        self.assertEqual(fine["excluded_by_depth"], [0, 2])

    def test_point_checks_and_coverage(self):
        record = synthetic()
        result = study(record, .003, .001, .75, levels=3)
        self.assertTrue(result["feasible_witness"])
        self.assertEqual(sum(F(count, 2**i) for i, count in enumerate(result["excluded_by_depth"]))+
                         sum(F(1, 2**r["depth"]) for r in result["retained"]), 1)
        zero = study(record, .003, .001, .75, [0, 0])
        self.assertIn("uniform", zero["retained"][0])

    def test_validate_and_round_outwards(self):
        r = synthetic()
        shift = F(1, 30000)
        shifted_record = shifted(r, shift, shift)
        for (start, _), (bounds, _) in zip(r["windows_s"], shifted_record["windows_s"]):
            self.assertTrue(bounds[0] <= F(start[0])+shift <= bounds[1])
        r["windows_s"][0][0][0] -= .0001
        with self.assertRaises(ValueError):
            study(r, .003, .001, .75)
