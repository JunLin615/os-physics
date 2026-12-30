from fractions import Fraction as F
import unittest

from benchmarks.panel_step_box import fit, response_box, study
from benchmarks.panel_probe_step import synthetic


class StepBox(unittest.TestCase):
    def test_exact_gain_and_baseline(self):
        rows = [(F(i, 4), F(i, 4)) for i in range(4)]
        result = fit([3, 5, 7, 9], 0, rows)
        self.assertEqual(result["amplitude_K"], [8, 8])
        self.assertEqual(result["witness"], dict(amplitude_K="8", baseline_K="3"))
        self.assertTrue(fit([3, 5, 7, 8], 0, rows)["excluded"])
        self.assertTrue(fit([3]*4, 0, rows)["excluded"])

    def test_inconclusive_box_is_not_a_witness(self):
        rows = [(F(0), F(0)), (F(0), F(1))]
        r = fit([3, 4], 0, rows)
        self.assertEqual(r["amplitude_K"], [1, None])
        self.assertIn("unresolved", r)
        self.assertNotIn("witness", r)
        self.assertFalse(r["excluded"])

    def test_distinguish_even_when_prony_is_unresolved(self):
        record = synthetic(error_K=.0001)
        for mean in [.003, .0031]:
            self.assertTrue(study(record, mean, [0, 9.8e-6], [0, 1])["full"]["excluded"])
            self.assertTrue(study(record, mean, [.001]*2, [.25]*2)["full"]["excluded"])
        result = study(record, .003, [.001]*2, [.75]*2)
        self.assertIn("witness", result["full"])
        record["samples_K"][-1] += .001
        bad = study(record, .003, [.001]*2, [.75]*2)
        self.assertTrue(bad["full"]["excluded"])
        self.assertEqual(result["first_five"], bad["first_five"])

    def test_path_ranges(self):
        band = response_box(.003, 7, .003, [.0005, .001], [.25, .75])
        for w in (.25, .55, .75):
            for d in (.0005, .0006, .001):
                point = response_box(.003, 7, .003, [d]*2, [w]*2)
                for (lo, hi), (a, b) in zip(band, point):
                    self.assertTrue(lo <= a <= b <= hi)
        with self.assertRaises(ValueError):
            response_box(.003, 7, .003, [0, .0015], [0, 1])
