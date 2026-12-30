import unittest

import numpy as np

from benchmarks.fixture_feedback import study
from benchmarks.fixture_trace_exact import exact, frozen


class TraceError(unittest.TestCase):
    def test_independent_integral_and_peak(self):
        x, w = np.polynomial.legendre.leggauss(5)
        u, t = np.meshgrid((x+1)/2, (x+1)/2)
        v = u*t
        weight = u*np.outer(w, w)/2
        e = u*v-v
        result = exact([[0, 0], [0, 1]], 1)
        self.assertAlmostEqual(result["mean_K"], np.sum(weight*e))
        self.assertAlmostEqual(result["rms_K"], np.sqrt(np.sum(weight*e*e)))
        self.assertEqual(result["max_abs_K"], .25)
        cancelled = exact([[0, 0, 0], [0, 1, 0]], 2)
        self.assertEqual(cancelled["mean_K"], 0.)
        self.assertEqual(cancelled["max_abs_K"], .125)
        self.assertAlmostEqual(cancelled["rms_K"], result["rms_K"]/np.sqrt(8))

    def test_no_curvature(self):
        self.assertEqual(max(exact([[1, 2], [3, 4]], 5).values()), 0.)
        with self.assertRaises(ValueError):
            exact([[0, 1]], 1)
        with self.assertRaises(ValueError):
            exact(np.ones((2, 2)), 0)
        self.assertEqual(frozen(dict(unresolved="lost")), dict(unresolved="lost"))

    def test_frozen_comparison(self):
        source = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5)
        out = frozen(source, [1, 2])
        self.assertAlmostEqual(out["tilt_change_nrad"], 0., places=8)
        for row in out["rows"]:
            self.assertGreater(row["exact"]["max_abs_K"], 1.e-8)
            for key in ("mean_K", "rms_K"):
                self.assertAlmostEqual(row[key], row["exact"][key], places=13)
            self.assertLess(abs(row["extra_change_W"]), row["bound_W"])
