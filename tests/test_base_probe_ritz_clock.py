import unittest

import numpy as np

from benchmarks.base_probe_ritz import problem, study as nominal
from benchmarks.base_probe_ritz_clock import study
from benchmarks.base_sync import _propagate


class Clock(unittest.TestCase):
    def test_common_witness(self):
        row = study(2, per_ms=10)
        self.assertIn("splits", row["unresolved"][0]["unresolved"])
        np.testing.assert_allclose([w["nominal_m"] for w in row["windows"]],
                                   nominal(2)["predicted_m"], atol=1e-15, rtol=0.)
        meta, w, proj, f, ts, c, tau = problem(2, (.07, .09, .05, .07), (0., 0.))
        result = row["second_minus_first"]
        for n, target in [(len(w), result["full"]), (9, result["trials"][0]["predicted"])]:
            for side in ("min", "max"):
                windows = np.asarray(meta["windows_s"])+target[side+"_offset_s"]
                area = _propagate(w[:n], proj[:n], f[:, :n], ts, windows.ravel(), c[:n], tau,
                                  False, integrate=True)
                means = np.diff(area.reshape(2, 2))/np.diff(windows)
                self.assertAlmostEqual(float(means[1, 0]-means[0, 0]), target[side+"_m"], delta=1e-14)

    def test_nested_grid(self):
        a, b = [study(2, per_ms=k)["second_minus_first"]["full"] for k in (1, 10)]
        self.assertLess(b["min_m"], a["min_m"])
        self.assertGreater(b["max_m"], a["max_m"])
        with self.assertRaises(ValueError):
            study(2, per_ms=0)
