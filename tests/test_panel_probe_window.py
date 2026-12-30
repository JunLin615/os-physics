import math
import unittest

from benchmarks.panel_probe_step import synthetic
from benchmarks.panel_probe_window import study


class ProbeWindow(unittest.TestCase):
    def test_recover_directly_integrated_readings(self):
        # Composite Simpson, independent of the exponential average formula.
        n = 100
        def read(t):
            return 302-2*(.75*math.exp(-t/.0025)+.25*math.exp(-t/.0045))
        def sample(t):
            return sum((1 if i in (0, n) else 2 if i%2 == 0 else 4)*read(t+.002*i/n)
                       for i in range(n+1))/(3*n)
        record = dict(samples_K=[sample(.001+i*.003) for i in range(7)], period_s=.003,
                      error_K=1.e-8)
        result = study(record, [.001]*2, [.002]*2)
        self.assertLess(result["apparent"]["fast_weight"][1], .7)
        for key, target in (("mean_s", .003), ("fast_weight", .75)):
            self.assertLess(result[key][0], target)
            self.assertGreater(result[key][1], target)

    def test_common_window_contains_point_checks(self):
        r = synthetic()
        box = study(r, [0., .001], [0., .002])
        self.assertLess(box["fast_weight"][1], .81)
        for t in (0., .0005, .001):
            for width in (0., 1.e-13, .001, .002):
                point = study(r, [t]*2, [width]*2)
                for k in ("mean_s", "fast_weight"):
                    self.assertLessEqual(box[k][0], point[k][0])
                    self.assertGreaterEqual(box[k][1], point[k][1])

    def test_retain_uncertainty_or_conflict(self):
        self.assertIn("unresolved", study(synthetic(error_K=.0001)))
        record = synthetic()
        record["samples_K"][-1] += .001
        self.assertIn("incompatible", study(record))
        with self.assertRaises(ValueError):
            study(record, [-.001, 0.])
