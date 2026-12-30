from fractions import Fraction as F
import math
import unittest

from mpmath.ctx_iv import MPIntervalContext

from benchmarks.panel_variable_windows import rise, study, synthetic


class VariableWindows(unittest.TestCase):
    def test_trigger_cut(self):
        ctx = MPIntervalContext()
        ctx.dps = 45
        for start, width, expected in ((-1., 1., 0.), (0., 0., 0.), (1., 0., 1-math.exp(-1)),
                                       (-1., 2., .5*math.exp(-1)), (0., 1., math.exp(-1))):
            result = rise(ctx, ctx.mpf(1), start, width)
            self.assertAlmostEqual(float(result.a), expected)
            self.assertAlmostEqual(float(result.b), expected)

    def test_target_witness_and_conflict(self):
        r = synthetic()
        self.assertIn("witness", study(r, .003, .001, .75)["full"])
        self.assertTrue(study(r, .0031, .001, .75)["full"]["excluded"])
        for pair, _ in r["windows_s"]:
            pair[0] -= .0002
            pair[1] += .0002
        for mean in (.003, .0031):
            out = study(r, mean, .001, .75)
            w = out["full"]["adjustable_witness"]
            for v, t, (a, b) in zip(r["samples_K"], w["targets"], out["responses"], strict=True):
                self.assertTrue(a <= F(t) <= b)
                y = F(w["baseline_K"])+F(w["amplitude_K"])*F(t)
                self.assertLessEqual(abs(y-F(v)), F(r["error_K"]))

    def test_width_extremes_and_missing_window(self):
        r = synthetic()
        r["windows_s"][0][1] = [0., .002]
        bounds = study(r, .003, .001, .75)["responses"][0]
        self.assertEqual(bounds[0], 0)
        self.assertGreater(bounds[1], .1)
        r["windows_s"].pop()
        with self.assertRaises(ValueError):
            study(r, .003, .001, .75)
