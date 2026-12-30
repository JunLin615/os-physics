import math
import unittest

from benchmarks.panel_probe_step import infer, synthetic


class ProbeStep(unittest.TestCase):
    def test_exact_geometric_progressions_with_gain_and_offset(self):
        # Dyadic observations, poles 1/4 and 1/2, 8 K total change.
        values = [315-2*(.25**i)-6*(.5**i) for i in range(7)]
        r = infer(values, .002, 0.)
        for key, target in (("fast_weight", .25), ("fast_s", .002/math.log(4)),
                            ("slow_s", .002/math.log(2))):
            lo, hi = r[key]
            self.assertLessEqual(lo, target)
            self.assertGreaterEqual(hi, target)
            self.assertLess(hi-lo, 1.e-14)
        self.assertEqual(len(r["holdout_residuals_K"]), 2)
        self.assertNotIn("incompatible", r)

    def test_errors_and_independent_late_reading(self):
        record = synthetic(error_K=1e-6)
        for i in range(7):
            record["samples_K"][i] += (-1)**i*9e-7
        r = infer(**record)
        for key, target in (("fast_s", .0025), ("slow_s", .0045),
                            ("fast_weight", .75), ("spread_s", .001)):
            lo, hi = r[key]
            self.assertLess(lo, target)
            self.assertGreater(hi, target)
        self.assertNotIn("incompatible", r)
        record["samples_K"][-1] += .001
        bad = infer(**record)
        self.assertIn("incompatible", bad)
        self.assertEqual(r["fast_weight"], bad["fast_weight"])
        self.assertGreater(bad["holdout_residuals_K"][-1][0], 0)

    def test_ambiguity_and_invalid_records(self):
        self.assertIn("unresolved", infer(**synthetic(error_K=1.e-4)))
        self.assertIn("unresolved", infer([1-.5**i for i in range(5)], 1, 0))
        self.assertIn("incompatible", infer([1, 2, 3, 2, 1], 1, 0))
        for values, period, error in (([0]*4, 1, 0), ([1]*5, 0, 0),
                                      ([math.nan]*5, 1, 0), ([1]*5, 1, -1)):
            with self.assertRaises(ValueError):
                infer(values, period, error)
